"""CI runs one job per test file, listed by hand in .github/workflows/tests.yml; a new test
file left off that list would never run there. This keeps the list and the files in step."""
import re
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
WORKFLOW = TESTS.parents[1] / '.github' / 'workflows' / 'tests.yml'


def test_ci_runs_every_test_file_and_only_those():
  if not WORKFLOW.exists():
    pytest.skip('no workflow next to the package')
  listed = re.findall(r'^\s*test-file:\s*(\S+)\s*$', WORKFLOW.read_text(), re.M)
  assert len(listed) == len(set(listed)), 'a test file is listed twice'
  files = {f'pepmatch/tests/{p.name}' for p in TESTS.glob('test_*.py')}
  assert set(listed) == files, {'not in CI': sorted(files - set(listed)), 'no such file': sorted(set(listed) - files)}
  assert re.search(r'^\s*run: pytest \$\{\{ matrix\.test-file \}\}\s*$', WORKFLOW.read_text(), re.M), 'jobs do not run their file'
