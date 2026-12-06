"""Every code example in README.md runs as written: each ```python block is executed, and each
pepmatch-* command in a ```bash block is run through its entry point, in a folder holding the
files the examples name. The README reads as one session, so a block starts with the imports
of the blocks before it, as it would for a reader who ran them in order. A pepmatch-match
command must write a file with rows, and the Terminal Output block is compared with a real run
of the Quick Start, numbers aside.

Those files are small stand-ins written here, built so that every example finds something, and
a `df` an example makes must hold a hit. Set PEPMATCH_README_DATA to a folder with real files
(human.fasta, peptides.fasta, ... and their indexes) to run the examples on real data instead;
whether a real file holds an example's peptides is up to the file, so that check is skipped."""
import os
import random
import re
import sys
from pathlib import Path

import pytest

from pepmatch import shell

README = Path(__file__).resolve().parents[2] / 'README.md'
REAL_DATA = os.environ.get('PEPMATCH_README_DATA')
FENCE = re.compile(r'^```(.*)$', re.M)
BLOCK = re.compile(r'^```(python|bash)\n(.*?)^```', re.M | re.S)
LANGUAGES = {'python', 'bash', ''}   # '' is the Terminal Output block, shown, not run
COMMANDS = {'pepmatch-preprocess': shell.run_preprocessor, 'pepmatch-match': shell.run_matcher}
AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'


def _blocks():
  if not README.exists():   # an installed package has no README to check
    return []
  text = README.read_text()
  blocks, imports = [], []
  for match in BLOCK.finditer(text):
    kind, code = match.groups()
    heading = re.findall(r'^#+ (.+)$', text[:match.start()], re.M)[-1]
    blocks.append(pytest.param(kind, code, '\n'.join(imports), id=f'{heading} ({len(blocks) + 1})'))
    if kind == 'python':
      imports += [line for line in code.splitlines() if line.startswith(('from ', 'import '))]
  return blocks


def _section_block(heading):
  """The first fenced block after `### heading`, without its fences."""
  text = README.read_text()
  section = text[text.index(f'### {heading}\n'):]
  return re.search(r'^```[^\n]*\n(.*?)^```', section, re.M | re.S).group(1)


def _header(name, i):
  return f'>sp|P{i:05d}|{name}_HUMAN {name} protein OS=Homo sapiens OX=9606 GN={name} PE=1 SV=1'


def _write_stand_ins(folder):
  """The files the examples read: proteomes holding the README's peptides and epitopes, query
  files with exact, substituted, inserted and deleted forms of them, so every kind of search
  finds hits, and short entries, so the reverse search runs."""
  rng = random.Random(0)

  def seq(n):
    return ''.join(rng.choice(AMINO_ACIDS) for _ in range(n))

  peptides = ['YLLDLHSYL', 'GLCTLVAML', 'MKTAYIAKQRQISF', 'SIINFEKL']
  proteins = [seq(30) + p + seq(30) for p in peptides] + [seq(200) for _ in range(5)] + ['KTAYIAKQ', 'HSYLGLC']
  (folder / 'human.fasta').write_text(''.join(f'{_header(f"H{i}", i)}\n{p}\n' for i, p in enumerate(proteins, 1)))
  queries = peptides + ['FAKEPEPTIDE', 'GLCTLVML']   # no match; one residue deleted
  (folder / 'peptides.fasta').write_text(''.join(f'>pep{i}\n{p}\n' for i, p in enumerate(queries, 1)))
  mutated = ['YLLDLHSYV', 'GLCTLVAMA', 'MKTAYIAKQRQISW', 'SIINFEKV', 'MKTAYIAKQWRQISF', 'YLLDLHYL']
  (folder / 'neoepitopes.fasta').write_text(''.join(f'>neo{i}\n{p}\n' for i, p in enumerate(mutated, 1)))
  epitopes = ['KTAYIAKQ', 'LDLHSYL', 'TLVAML', 'QRQIS']
  (folder / 'epitopes.fasta').write_text(''.join(f'{_header(f"E{i}", i)}\n{p}\n' for i, p in enumerate(epitopes, 1)))
  # A polyprotein long enough for the README's epitope positions, holding both epitopes.
  polyprotein = list(seq(3000))
  for residues in ('R377, Q408, Q432, H433, F436', 'S2760, V2763, E2773, D2805, T2819'):
    for residue in residues.split(', '):
      polyprotein[int(residue[1:]) - 1] = residue[0]
  peptide_at = 'YLLDLHSYL'
  polyprotein[1000:1000 + len(peptide_at)] = peptide_at
  (folder / 'sars-cov-2.fasta').write_text(f'>sp|P0DTD1|R1AB_SARS2 Replicase polyprotein 1ab OS=SARS-CoV-2 OX=2697049 '
                                           f'GN=rep PE=1 SV=1\n{"".join(polyprotein)}\n')


def _found_something(df):
  """Whether a results frame (Polars or pandas) holds at least one hit."""
  if 'Count' in df.columns:
    return int(df['Count'].sum()) > 0
  matched = df['Matched Sequence']
  return matched.null_count() < len(matched) if hasattr(df, 'to_pandas') else bool(matched.notna().any())


def _files(folder):
  return {f.name: f.stat().st_mtime_ns for f in folder.iterdir()}


@pytest.fixture
def examples_folder(tmp_path, monkeypatch):
  if REAL_DATA:
    for f in Path(REAL_DATA).iterdir():
      os.symlink(f.resolve(), tmp_path / f.name)
  else:
    _write_stand_ins(tmp_path)
  monkeypatch.chdir(tmp_path)
  return tmp_path


def test_every_code_block_is_one_this_test_runs():
  """A fence written ```py, ```sh or with a trailing space would be skipped without a word."""
  if not README.exists():
    pytest.skip('no README.md next to the package')
  opening = FENCE.findall(README.read_text())[::2]
  assert set(opening) <= LANGUAGES, f'code blocks this test does not run: {sorted(set(opening) - LANGUAGES)}'
  kinds = [p.values[0] for p in _blocks()]
  assert len(kinds) == sum(lang in ('python', 'bash') for lang in opening)
  assert kinds.count('python') >= 10 and kinds.count('bash') >= 3


@pytest.mark.parametrize('kind, code, earlier_imports', _blocks())
def test_a_readme_example_runs_as_written(examples_folder, monkeypatch, kind, code, earlier_imports):
  if kind == 'python':
    if "output_format='pandas'" in code:
      pytest.importorskip('pandas')
    session = {'__name__': '__readme__'}
    exec(earlier_imports, session)
    exec(compile(code, str(README), 'exec'), session)
    if 'df' in session and not REAL_DATA:
      assert _found_something(session['df']), 'the example found nothing'
    return
  for line in code.strip().splitlines():
    command, *args = line.split()
    if command == 'pip':   # installing is not this test's job
      continue
    before = _files(examples_folder)
    monkeypatch.setattr(sys, 'argv', [command, *args])
    COMMANDS[command]()
    if command == 'pepmatch-match':
      written = [examples_folder / name for name, mtime in _files(examples_folder).items()
                 if before.get(name) != mtime and not name.endswith(('.pepidx', '.pepidx.source'))]
      assert len(written) == 1, f'{line!r} wrote {written}'
      lines = written[0].read_bytes().splitlines()
      assert len(lines) > 1 if written[0].suffix in ('.csv', '.tsv') else written[0].stat().st_size > 0


def test_the_terminal_output_block_matches_a_run(examples_folder, capsys):
  """The Terminal Output block is the Quick Start with max_mismatches=1, run with its indexes
  already built. Numbers and k lists differ with the data, so both are compared without them."""
  if not README.exists():
    pytest.skip('no README.md next to the package')
  quick_start = _section_block('Quick Start')
  assert 'max_mismatches=0' in quick_start and 'print(df)' in quick_start
  code = quick_start.replace('max_mismatches=0', 'max_mismatches=1').replace('print(df)', '')
  exec(code, {'__name__': '__readme__'})   # builds any missing index
  capsys.readouterr()
  exec(code, {'__name__': '__readme__'})

  def shape(lines):
    lines = [re.sub(r'\d[\d,.]*', 'N', line) for line in lines.strip().splitlines()]
    return [re.sub(r'k=N(,N)*', 'k=K', line) for line in lines]

  assert shape(capsys.readouterr().out) == shape(_section_block('Terminal Output'))
