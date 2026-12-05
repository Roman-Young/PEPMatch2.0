import sys

import pytest

import pepmatch.shell as shell
from pepmatch import Matcher
from pepmatch.benchmarker import Benchmarker
from pepmatch.matcher import check_search_options

# max_mismatches and max_indels default to "not set" (None), so a search can tell a budget it
# was given, even 0, from one it was not: best match takes them as ceilings, where 0 turns
# that kind of edit off. Everywhere else, not set means 0, exactly as before.
PROTEOME = '>sp|P1|P1 A OS=Test OX=1 GN=A PE=1 SV=1\nGGGGMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGGGG\n'


@pytest.fixture
def fasta(tmp_path):
  path = tmp_path / 'p.fasta'
  path.write_text(PROTEOME)
  return path


def matcher(fasta, tmp_path, **kwargs):
  return Matcher(query=['MKTAYIAKQ'], proteome_file=str(fasta), preprocessed_files_path=str(tmp_path), **kwargs)


def test_budgets_not_passed_are_not_set_and_searched_as_zero(fasta, tmp_path):
  m = matcher(fasta, tmp_path)
  assert (m.mismatch_cap, m.indel_cap) == (None, None)
  assert (m.max_mismatches, m.max_indels) == (0, 0)


@pytest.mark.parametrize('kwargs, caps', [
  ({'max_mismatches': 0}, (0, None)),
  ({'max_mismatches': 2}, (2, None)),
  ({'max_indels': 0}, (None, 0)),
  ({'max_indels': 1}, (None, 1)),
  ({'max_mismatches': None, 'max_indels': None}, (None, None)),
])
def test_a_budget_passed_is_kept_as_given(fasta, tmp_path, kwargs, caps):
  m = matcher(fasta, tmp_path, **kwargs)
  assert (m.mismatch_cap, m.indel_cap) == caps
  assert (m.max_mismatches, m.max_indels) == tuple(c or 0 for c in caps)


def test_not_set_and_zero_give_the_same_search(fasta, tmp_path):
  default = matcher(fasta, tmp_path).match()
  assert default.equals(matcher(fasta, tmp_path, max_mismatches=0).match())
  assert default.equals(matcher(fasta, tmp_path, max_indels=0).match())


@pytest.mark.parametrize('args', [(None, None), (None, 1), (2, None), (0, 0), (0, 2)])
def test_check_search_options_accepts_unset_budgets(args):
  check_search_options(*args)


@pytest.mark.parametrize('args, message', [
  ((-1, None), 'must be >= 0'),
  ((None, -1), 'must be >= 0'),
  ((None, 3), 'max_indels > 2'),
  ((1, 1), 'mutually exclusive'),
])
def test_check_search_options_still_rejects_bad_budgets(args, message):
  with pytest.raises(ValueError, match=message):
    check_search_options(*args)


@pytest.mark.parametrize('argv, caps', [
  ([], (None, None)),
  (['-m', '0'], (0, None)),
  (['-m', '2'], (2, None)),
  (['-i', '1'], (None, 1)),
])
def test_the_cli_passes_a_budget_only_when_given(monkeypatch, argv, caps):
  seen = {}

  class Capture:
    def __init__(self, **kwargs):
      seen.update(kwargs)

    def match(self):
      pass
  monkeypatch.setattr(shell, 'Matcher', Capture)
  monkeypatch.setattr(sys, 'argv', ['pepmatch-match', '-q', 'q.txt', '-p', 'p.fasta', *argv])
  shell.run_matcher()
  assert (seen['max_mismatches'], seen['max_indels']) == caps


def test_the_benchmark_hook_leaves_best_match_uncapped(fasta, tmp_path):
  # The benchmark parameters code best match as max_mismatches = -1; passing 0 instead would
  # turn mismatches off once best match takes budgets as ceilings.
  query = tmp_path / 'q.txt'
  query.write_text('MKTAYIAKQ\n')
  bench = Benchmarker('test', query, fasta, [9], -1, {})
  assert bench.matcher.best_match and bench.matcher.mismatch_cap is None
  assert Benchmarker('test', query, fasta, [9], 2, {}).matcher.mismatch_cap == 2


@pytest.mark.parametrize('kwargs', [
  {'max_mismatches': 2.0}, {'max_mismatches': 0.0}, {'max_indels': 1.0}, {'max_mismatches': '1'},
  {'max_mismatches': 2.0, 'best_match': True},
])
def test_a_budget_must_be_a_whole_number(fasta, tmp_path, kwargs):
  # Checked up front: best match will compute with the ceilings, and the engine takes ints.
  with pytest.raises(TypeError, match='whole number'):
    matcher(fasta, tmp_path, **kwargs)


def test_integer_like_budgets_become_plain_ints(fasta, tmp_path):
  np = pytest.importorskip('numpy')
  m = matcher(fasta, tmp_path, max_mismatches=np.int64(2), best_match=True)
  assert m.mismatch_cap == 2 and type(m.mismatch_cap) is int


def test_indels_with_discontinuous_epitopes_still_raise(fasta, tmp_path):
  with pytest.raises(ValueError, match='max_indels and discontinuous epitopes'):
    Matcher(query=['N5, A10'], proteome_file=str(fasta), preprocessed_files_path=str(tmp_path), max_indels=1)
