#!/usr/bin/env python3
"""Figure 5: PEPMatch 2.0 search time per query as a function of query length.

Two stacked panels (1 indel, 2 indels) on one shared log y-axis, in Figure 4's style:
  PEPMatch 2.0, k per length   blue solid, circles   (each length searched at its own k)
  PEPMatch 2.0, fixed k        blue dotted, open triangles (k=4 / k=3: Figure 4's k)
  Brute Force (naive)          red dashed, squares   (64-thread equivalent per query)
Shaded bands mark where the seed length k changes; each band is labelled once.

Y = engine (Rust search) time per additional query, (T_10k - T_1k) / 9,000, median of 3
repeats, from time-per-length.py. The speedup to the Python output step does not affect
these lines: the engine timer never runs it. Every value is read from the per-length
tables; none is typed into this script.

  plot-figure5.py --results <per-length results dir> --outdir results/figures-annotation
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

BLUE, RED = '#3b5bdb', '#e23b3b'
INK, MUTED, GRID, BAND = '#000000', '#888888', '#e0e0e0', '#f2f2f2'


def read_tsv(path):
  with open(path) as f:
    return list(csv.DictReader(f, delimiter='\t'))


def series(summary, d, arm):
  rows = sorted((r for r in summary if int(r['indels']) == d and r['arm'] == arm),
                key=lambda r: int(r['length']))
  return ([int(r['length']) for r in rows],
          [float(r['engine_marginal_ms_per_query']) for r in rows],
          [int(r['k']) for r in rows])


def main():
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawDescriptionHelpFormatter)
  p.add_argument('--results', required=True)
  p.add_argument('--outdir', required=True)
  args = p.parse_args()
  res, outdir = Path(args.results), Path(args.outdir)
  outdir.mkdir(parents=True, exist_ok=True)

  summary = read_tsv(res / 'per-length-summary.tsv')
  bf = read_tsv(res / 'per-length-bf.tsv')
  info = dict(line.rstrip('\n').split('\t', 1) for line in open(res / 'run-info.txt'))
  low = [r for r in summary if float(r['recall_min']) != 100.0]
  low += [r for r in bf if float(r['recall']) != 100.0]
  if low:
    raise SystemExit(f'Refusing to plot: {len(low)} rows below 100% recall')

  plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'],
                       'pdf.fonttype': 42, 'ps.fonttype': 42})
  fig, axes = plt.subplots(2, 1, figsize=(7.5, 9.0), sharex=True, sharey=True)

  for ax, d in zip(axes, (1, 2)):
    xs, ys, ks = series(summary, d, 'per-length')
    fx, fy, fk = series(summary, d, 'fixed-k')
    bx = sorted(int(r['length']) for r in bf if int(r['indels']) == d)
    by = [float(next(r['ms_per_query_at_threads'] for r in bf
                     if int(r['indels']) == d and int(r['length']) == L)) for L in bx]

    # One shaded band per k step (alternating), labelled once at the top.
    start, shade = 0, False
    for i in range(1, len(xs) + 1):
      if i == len(xs) or ks[i] != ks[i - 1]:
        lo, hi = xs[start] - 0.5, xs[i - 1] + 0.5
        if shade:
          ax.axvspan(lo, hi, color=BAND, zorder=0, lw=0)
        ax.text((lo + hi) / 2, 0.97, f'k={ks[start]}', transform=ax.get_xaxis_transform(),
                ha='center', va='top', fontsize=9, color=MUTED)
        shade = not shade
        start = i

    ax.plot(bx, by, color=RED, linestyle='--', marker='s', markersize=7, linewidth=2.5,
            label='Brute Force (naive)', zorder=3)
    ax.plot(xs, ys, color=BLUE, linestyle='-', marker='o', markersize=7, linewidth=2.5,
            label='PEPMatch 2.0, k per length', zorder=4)
    fixed = max(set(fk), key=fk.count)
    ax.plot(fx, fy, color=BLUE, linestyle=':', marker='^', markersize=7, linewidth=2,
            markerfacecolor='white', markeredgewidth=1.6,
            label=f'PEPMatch 2.0, fixed k = {fixed}', zorder=3)

    ax.set_yscale('log')
    ax.set_title(f'Synthetic {d}-indel: search time per query by query length',
                 fontsize=13, fontweight='bold', color=INK, pad=8)
    ax.set_ylabel('Search time per query (ms)', fontsize=12, color=INK)
    ax.grid(True, which='major', color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ('top', 'right'):
      ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
      ax.spines[side].set_color('#aaaaaa')
    ax.tick_params(labelsize=11)
    ax.legend(fontsize=10, frameon=False, loc='center right', bbox_to_anchor=(1.0, 0.62))

  axes[1].set_xlabel('Query length (residues)', fontsize=12, color=INK)
  axes[1].set_xticks(range(8, 26))
  axes[1].set_xlim(7.4, 25.6)
  lo = min(min(series(summary, d, a)[1]) for d in (1, 2) for a in ('per-length', 'fixed-k'))
  hi = max(float(r['ms_per_query_at_threads']) for r in bf)
  axes[0].set_ylim(lo / 2.5, hi * 12)       # headroom for the k labels above brute force
  fig.text(0.5, 0.005, 'All methods return 100% recall at every length. PEPMatch: engine '
           f'search time per additional query, median of 3 repeats, {info["threads"]} threads.',
           ha='center', va='bottom', fontsize=9, color=MUTED)
  fig.tight_layout(rect=(0, 0.025, 1, 1))
  stem = outdir / 'per-length-timing'
  for ext in ('png', 'pdf'):
    fig.savefig(f'{stem}.{ext}', dpi=200, bbox_inches='tight', facecolor='white')
  print(f'wrote {stem}.png/.pdf')


if __name__ == '__main__':
  main()
