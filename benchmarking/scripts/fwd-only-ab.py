"""Forward-only A/B: is the branch's forward search slower than master's, or is the slowdown
only the cost of the new reverse (Short Targets) search?

Three arms (two builds, the branch run twice), plus an optional fourth, all on the same queries,
node, thread count and index files:

  master        master's search (no reverse search exists)
  branch-fwd    the branch with the reverse search switched off (phase2-check.py --no-reverse):
                what is left is the forward search the branch shares with master
  branch-full   the branch as users get it (reverse search on)
  before-full   optional (a third --variant): an earlier build of the branch, as shipped, to
                time a change to the branch on the same node, interleaved with the rest

Reported per set x mode x thread count (medians of warm runs, interleaved so that node drift
hits all three alike):

  fwd_over_master    branch-fwd / master    ~1.0 means the forward search costs the same
  full_over_master   branch-full / master   what a user sees
  reverse_cost_s     branch-full - branch-fwd, the price of the reverse search itself
  full_over_before   branch-full / before-full (with a third variant): below 1.0, the change helped

Builds are given as --variant NAME=FOLDER, each an unpacked wheel (the site-master and
site-branch folders of a phase 2 run). The query sets are the phase 2 ones (same seed).

A set named epitopes-N searches an epitope database instead of the proteome: N entries of 8-25 aa
cut from human proteins, against 10,000 queries of 15-20 aa. About 30% of the queries are planted
around an entry, with 0-2 edits, so only the reverse search can find that entry. planted_found
says how many of the plants within the mode's budget branch-full found; a miss is a problem.

  fwd-only-ab.py --workdir W --outdir R --variant master=DIR --variant branch=DIR
                 [--variant before=DIR] [--sets epitopes-100000,epitopes-1000000] [--smoke]

Output in --outdir: fwd-only-ab.tsv (one line per config), fwd-only-ab.jsonl (everything),
run-info.txt.
"""
import argparse
import csv
import importlib.util
import json
import os
import platform
import random
import re
import shutil
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location('phase2_check', HERE / 'phase2-check.py')
p2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(p2)

# (label, which build, extra worker flags)
ARMS = [('master', 0, []), ('branch-fwd', 1, ['--no-reverse']), ('branch-full', 1, [])]
TSV = ['set', 'queries', 'mode', 'threads', 'master_s', 'branch_fwd_s', 'branch_full_s', 'reverse_cost_s',
       'fwd_over_master', 'full_over_master', 'reverse_timed_s', 'master_runs', 'fwd_runs', 'full_runs',
       'fwd_spread', 'rows_master', 'rows_fwd', 'rows_full', 'rows_ok', 'problem']
BEFORE_TSV = ['before_full_s', 'full_over_before', 'before_reverse_timed_s', 'rows_before']
EDITS = {'exact': ('sub', 0), 'mm1': ('sub', 1), 'mm2': ('sub', 2), 'indel1': ('indel', 1), 'indel2': ('indel', 2)}
# How often each kind of plant is made: (kind, edits).
PLANTS = [('sub', 0)] * 30 + [('sub', 1)] * 20 + [('sub', 2)] * 15 + [('indel', 1)] * 20 + [('indel', 2)] * 15


def epitope_set(proteins, n_entries, n_queries, folder):
  """An epitope database and its queries: (database FASTA, query FASTA, plants).
  plants: [(query ID, entry ID, kind, edits)], only those whose entry is shorter than the query."""
  folder.mkdir(parents=True, exist_ok=True)
  rng = random.Random(f'{p2.SEED}-epitopes-{n_entries}-{n_queries}')
  pool = [s for s in proteins if len(s) >= 40]
  database, queries = folder / f'epitopes-{n_entries}.fasta', folder / f'epitopes-{n_entries}-queries.fasta'
  entries, plants = [], []
  with open(database, 'w') as f:
    for i in range(n_entries):
      length = rng.randint(8, 15) if rng.random() < 0.8 else rng.randint(16, 25)
      protein = rng.choice(pool)
      start, name = rng.randrange(len(protein) - length + 1), f'EPI{i:07d}'
      f.write(f'>sp|{name}|{name} synthetic epitope OS=Homo sapiens OX=9606 GN={name} PE=1 SV=1\n'
              f'{protein[start:start + length]}\n')
      if length <= 17:
        entries.append((name, protein, start, length))
  with open(queries, 'w') as f:
    for i in range(n_queries):
      if rng.random() < 0.3:
        name, protein, start, length = rng.choice(entries)
        kind, edits = rng.choice(PLANTS)
        size = rng.randint(max(15, length + 1), 20)
        low = rng.randint(max(0, start + length - size), min(start, len(protein) - size))   # holds the whole entry
        entry = protein[start:start + length]
        edited = p2.substitute(entry, edits, rng) if kind == 'sub' else p2.indel(entry, edits, rng.random() < 0.5, rng)
        sequence = protein[low:start] + edited + protein[start + length:low + size]
        if len(sequence) > length:
          plants.append((f'Q{i:06d}', name, kind, edits))
      else:
        sequence = p2.cut(pool, rng.randint(15, 20), rng)
      f.write(f'>Q{i:06d}\n{sequence}\n')
  return database, queries, plants


def planted_found(dump, plants, mode):
  """(found, planted) among the plants whose edits fit the mode's budget."""
  import polars as pl
  kind, budget = EDITS[mode]
  wanted = {(q, e) for q, e, k, edits in plants if edits == 0 or (k == kind and edits <= budget)}
  hits = pl.read_parquet(dump, columns=['Query ID', 'Protein ID']).drop_nulls()
  return len(wanted & {(q, e.split('.')[0]) for q, e in hits.rows()}), len(wanted)


def skipped(rules, name, mode, threads):
  for rule in rules:
    parts = rule.split(':')
    if len(parts) >= 2 and name.startswith(parts[0]) and mode == parts[1] and (len(parts) < 3 or int(parts[2]) == threads):
      return True
  return False


def fmt(x, digits=3):
  return '' if x is None else f'{x:.{digits}f}'


def main():
  ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument('--workdir', required=True)
  ap.add_argument('--outdir', required=True)
  ap.add_argument('--variant', action='append', default=[],
                  help='NAME=FOLDER: master first, then the branch, then optionally an earlier branch build')
  ap.add_argument('--proteome', default=str(p2.BENCH / 'proteomes' / 'human.fasta'))
  ap.add_argument('--threads', default='64,4')
  ap.add_argument('--sets', default='mixed-100000,mixed-10000,short-10000')
  ap.add_argument('--modes', default='exact,mm1,counts_mm1,indel1,mm2')
  ap.add_argument('--skip', default='short-10000:mm2:4,mixed-100000:mm2:4,mixed-100000:indel1:4',
                  help='set:mode or set:mode:threads, comma separated: too slow to repeat')
  ap.add_argument('--repeats', type=int, default=5)
  ap.add_argument('--min-timed-s', type=float, default=5.0)
  ap.add_argument('--max-repeats', type=int, default=15)
  ap.add_argument('--cap-min', type=float, default=30)
  ap.add_argument('--smoke', action='store_true', help='tiny sets, one repeat: checks the plumbing in minutes')
  args = ap.parse_args()
  if len(args.variant) not in (2, 3) or any('=' not in v for v in args.variant):
    ap.error('give --variant master=FOLDER --variant branch=FOLDER [--variant before=FOLDER]')

  workdir, outdir = Path(args.workdir).resolve(), Path(args.outdir).resolve()
  workdir.mkdir(parents=True, exist_ok=True)
  outdir.mkdir(parents=True, exist_ok=True)
  args.workdir = workdir
  sites = [Path(spec.split('=', 1)[1]).resolve() for spec in args.variant]
  arms_all = ARMS + ([('before-full', 2, [])] if len(sites) == 3 else [])
  columns = TSV + (BEFORE_TSV if len(sites) == 3 else [])
  threads_list = [int(t) for t in args.threads.split(',')]
  wanted_sets, modes = args.sets.split(','), args.modes.split(',')
  rules = [r for r in args.skip.split(',') if r]
  proteome = Path(args.proteome).resolve()

  sizes, fixed = [10000, 100000], 10000
  if args.smoke:
    records = p2.read_fasta(proteome, limit=3000)
    proteome = workdir / 'human-smoke.fasta'
    proteome.write_text(''.join(f'>{h}\n{s}\n' for h, s in records))
    sizes, fixed, args.repeats, args.min_timed_s = [200], 200, 1, 0
    wanted_sets = ['mixed-200', 'short-200', 'epitopes-2000']
  proteins = [s for _, s in p2.read_fasta(proteome) if p2.clean(s)]
  query_sets = p2.synthetic_sets(proteins, sizes, fixed, workdir / 'queries')
  databases, plants = {}, {}
  for name in wanted_sets:
    if re.fullmatch(r'epitopes-\d+', name):
      databases[name], query_sets[name], plants[name] = epitope_set(proteins, int(name.split('-')[1]), fixed,
                                                                    workdir / 'queries')
  columns = columns + (['planted_found', 'planted'] if plants else [])
  missing = [s for s in wanted_sets if s not in query_sets]
  if missing:
    sys.exit(f'unknown set(s) {missing}; available: {sorted(query_sets)}')

  configs = [{'set': s, 'queries': p2.count_queries(query_sets[s]), 'mode': m, 'threads': t, 'query': query_sets[s]}
             for s in wanted_sets for m in modes for t in threads_list if not skipped(rules, s, m, t)]
  info = [f'host        : {platform.node()}', f'python      : {sys.version.split()[0]}', f'cpus        : {os.cpu_count()}',
          f'threads     : {args.threads}', 'variants    : ' + '  '.join(f'{p}' for p in sites),
          f'proteome    : {proteome}', f'sets        : {",".join(wanted_sets)}', f'modes       : {",".join(modes)}',
          f'repeats     : at least {args.repeats}, until {args.min_timed_s} s timed, at most {args.max_repeats}',
          f'configs     : {len(configs)}', f'started     : {time.strftime("%Y-%m-%dT%H:%M:%S%z")}']
  (outdir / 'run-info.txt').write_text('\n'.join(info) + '\n')
  print('\n'.join(info), flush=True)

  problems = 0
  with open(outdir / 'fwd-only-ab.jsonl', 'w') as log, open(outdir / 'fwd-only-ab.tsv', 'w', newline='') as table:
    out = csv.writer(table, delimiter='\t')
    out.writerow(columns)
    for number, config in enumerate(configs):
      arms = arms_all if number % 2 == 0 else arms_all[::-1]   # alternate the order, config to config
      got = {}
      for label, which, flags in arms:
        index_dir = workdir / 'idx' / label
        shutil.rmtree(index_dir, ignore_errors=True)
        index_dir.mkdir(parents=True)
        dump = workdir / f'dump-{label}.parquet'
        common = ['--query', str(config['query']), '--proteome', str(databases.get(config['set'], proteome)),
                  '--mode', config['mode'],
                  '--index-dir', str(index_dir), '--min-timed-s', str(args.min_timed_s),
                  '--max-repeats', str(args.max_repeats), *flags]
        cold = p2.run_worker(args, sites[which], ['--worker', 'compare', '--phase', 'cold', '--repeats', '1'] + common,
                             config['threads'], args.cap_min)
        if 'error' in cold or cold.get('capped'):
          got[label] = cold
          continue
        warm = p2.run_worker(args, sites[which], ['--worker', 'compare', '--phase', 'warm', '--dump', str(dump),
                                                  '--repeats', str(args.repeats)] + common, config['threads'], args.cap_min)
        warm['cold_s'] = cold.get('cold_s')
        got[label] = warm
        if label == 'branch-full' and 'warm_s' in warm and config['set'] in plants and config['mode'] in EDITS:
          warm['planted_found'], warm['planted'] = planted_found(dump, plants[config['set']], config['mode'])
        dump.unlink(missing_ok=True)
      shutil.rmtree(workdir / 'idx', ignore_errors=True)

      bad = [f'{k}: {v.get("error") or "capped"}' for k, v in got.items() if 'warm_s' not in v]
      m, f, b = (got.get(k, {}) for k in ('master', 'branch-fwd', 'branch-full'))
      ok = not bad
      if ok:
        # the forward-only branch must do the same job as master: same number of result rows.
        # (Not for counts: the branch gives a peptide with no hit a row with Count 0, master none.)
        rows_ok = config['mode'].startswith('counts') or m['rows'] == f['rows']
        ok = rows_ok
        if not rows_ok:
          bad.append(f'rows differ: master {m["rows"]}, branch-fwd {f["rows"]}')
        if b.get('planted_found') != b.get('planted'):
          ok = False
          bad.append(f'planted entries: found {b["planted_found"]} of {b["planted"]}')
        before = got.get('before-full')
        if before is not None and before['rows'] != b['rows']:
          ok = False
          bad.append(f'rows differ: before-full {before["rows"]}, branch-full {b["rows"]}')
      problems += bool(bad)
      line = [config['set'], config['queries'], config['mode'], config['threads']]
      if 'warm_s' in m and 'warm_s' in f and 'warm_s' in b:
        line += [fmt(m['warm_s']), fmt(f['warm_s']), fmt(b['warm_s']), fmt(b['warm_s'] - f['warm_s']),
                 fmt(f['warm_s'] / m['warm_s'], 2), fmt(b['warm_s'] / m['warm_s'], 2), fmt(b.get('reverse_s')),
                 m['warm_runs'], f['warm_runs'], b['warm_runs'], fmt(f['warm_max_s'] / f['warm_min_s'], 2),
                 m['rows'], f['rows'], b['rows'], 'yes' if ok else 'NO', '; '.join(bad)]
      else:
        line += [''] * 14 + ['NO', '; '.join(bad)]
      if len(sites) == 3:
        before = got.get('before-full', {})
        if 'warm_s' in before and 'warm_s' in b:
          line += [fmt(before['warm_s']), fmt(b['warm_s'] / before['warm_s'], 2), fmt(before.get('reverse_s')), before['rows']]
        else:
          line += [''] * 4
      if plants:
        line += [b.get('planted_found', ''), b.get('planted', '')]
      out.writerow(line)
      table.flush()
      log.write(json.dumps({**{k: str(v) if k == 'query' else v for k, v in config.items()}, 'arms': got}) + '\n')
      log.flush()
      print(f'{config["set"]:14} {config["mode"]:11} t{config["threads"]:<3} '
            f'master {line[4]:>8}  fwd {line[5]:>8}  full {line[6]:>8}  fwd/master {line[8]:>5}  full/master {line[9]:>5}'
            + (f'  before {line[20]:>8}  full/before {line[21]:>5}' if len(sites) == 3 else '')
            + (f'  planted {b["planted_found"]}/{b["planted"]}' if 'planted' in b else '')
            + (f'  PROBLEM: {"; ".join(bad)}' if bad else ''), flush=True)
  print(f'\nfinished {time.strftime("%Y-%m-%dT%H:%M:%S%z")}; problems: {problems}', flush=True)
  return 1 if problems else 0


if __name__ == '__main__':
  sys.exit(main())
