"""Every code example in README.md runs as written: each ```python block is executed, and each
pepmatch-* command in a ```bash block is run through its entry point, in a folder holding the
files the examples name. The README reads as one session, so a block starts with the imports
of the blocks before it, as it would for a reader who ran them in order. Those files are small stand-ins written here; set
PEPMATCH_README_DATA to a folder with real ones (human.fasta, peptides.fasta, ...) to run the
examples on real data instead."""
import os
import random
import re
import shutil
import sys
from pathlib import Path

import pytest

from pepmatch import shell

README = Path(__file__).resolve().parents[2] / 'README.md'
BLOCK = re.compile(r'^```(python|bash)\n(.*?)^```', re.M | re.S)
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


def _header(name, i):
  return f'>sp|P{i:05d}|{name}_HUMAN {name} protein OS=Homo sapiens OX=9606 GN={name} PE=1 SV=1'


def _write_stand_ins(folder):
  """The files the examples read: proteomes holding the README's peptides and epitopes, so the
  examples find hits, and short entries, so the reverse search runs."""
  rng = random.Random(0)

  def seq(n):
    return ''.join(rng.choice(AMINO_ACIDS) for _ in range(n))

  peptides = ['YLLDLHSYL', 'GLCTLVAML', 'MKTAYIAKQRQISF', 'SIINFEKL']
  proteins = [seq(30) + p + seq(30) for p in peptides] + [seq(200) for _ in range(5)] + ['KTAYIAKQ', 'HSYLGLC']
  (folder / 'human.fasta').write_text(''.join(f'{_header(f"H{i}", i)}\n{p}\n' for i, p in enumerate(proteins, 1)))
  (folder / 'peptides.fasta').write_text(''.join(f'>pep{i}\n{p}\n' for i, p in enumerate(peptides + ['FAKEPEPTIDE'], 1)))
  mutated = ['YLLDLHSYV', 'GLCTLVAMA', 'MKTAYIAKQRQISW', 'SIINFEKV']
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


@pytest.fixture
def examples_folder(tmp_path, monkeypatch):
  real = os.environ.get('PEPMATCH_README_DATA')
  if real:
    for f in Path(real).iterdir():
      os.symlink(f.resolve(), tmp_path / f.name)
  else:
    _write_stand_ins(tmp_path)
  monkeypatch.chdir(tmp_path)
  return tmp_path


def test_the_readme_has_examples():
  if not README.exists():
    pytest.skip('no README.md next to the package')
  kinds = [p.values[0] for p in _blocks()]
  assert kinds.count('python') >= 10 and kinds.count('bash') >= 3


@pytest.mark.parametrize('kind, code, earlier_imports', _blocks())
def test_a_readme_example_runs_as_written(examples_folder, monkeypatch, kind, code, earlier_imports):
  if kind == 'python':
    if "output_format='pandas'" in code:
      pytest.importorskip('pandas')
    session = {'__name__': '__readme__'}
    exec(earlier_imports, session)
    exec(compile(code, str(README), 'exec'), session)
    return
  for line in code.strip().splitlines():
    command, *args = line.split()
    if command == 'pip':   # installing is not this test's job
      continue
    monkeypatch.setattr(sys, 'argv', [command, *args])
    COMMANDS[command]()
  for written in examples_folder.glob('PEPMatch_results.*'):
    assert written.stat().st_size > 0
    shutil.move(written, examples_folder / f'kept_{written.name}')
