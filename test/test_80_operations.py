# Data-driven tests of all ILWIS operations; the cases are in operation_cases.py.
# Per operation:
#   test_<op>__<n>       runs case n and compares the result with its golden file
#                        (golden/<op>__<n>.json). A case without a golden file yet writes one and is
#                        reported as skipped "new golden": check the file, it becomes the expectation.
#                        With ILWIS_UPDATE_GOLDEN=1 differing goldens are overwritten instead of failing.
#   test_<op>__invalid   the first case with the name of a nonexistent object in place of its first
#                        raster/table/feature coverage input must raise an ILWIS exception, not crash
#                        or succeed. (Empty objects such as ilwis.Table() are valid input, not invalid.)
import os
import re
import tempfile
import unittest

import basetest  # noqa: F401  (sets up the package location before ilwis)
import ilwis
import fixtures
import snapshot
from operation_cases import CASES

HERE = os.path.dirname(os.path.abspath(__file__))
GOLDEN = os.path.join(HERE, 'golden')
UPDATE = os.environ.get('ILWIS_UPDATE_GOLDEN') == '1'
ILWIS_ERRORS = (ilwis.IlwisException, ilwis.InvalidObjectException)
# Name of an object that doesn't exist; one per test: an operation that (wrongly) accepts it creates
# an empty object with that name, which later tests would then find.
MISSING = 'doesnotexist_%s'
# results with values that differ from run to run, reduced to what is reproducible
NORMALIZE = {
    # pixel values are feature ids, which come from a process-wide counter: keep where they are
    'point2raster': lambda s: dict(s, values=[None if v is None else 1 for v in s['values']]),
    # the working catalog is a new temporary folder in every run
    'property': lambda s: dict(s, value='<working catalog>') if str(s.get('value')).startswith(
        'file:///' + TestOperations.workingDir.replace(os.sep, '/')) else s,
}
# operations without a test_<op>__invalid: they don't read their input
NO_INPUT_CHECK = {'range'}   # a placeholder for workflows; prepare() and execute() do nothing


def _ident(op):
    return re.sub(r'\W', '_', op)


def _runCase(test, op, index, case):
    if fixtures.hasTodo(case):
        test.skipTest('case %d has TODO arguments' % index)
    result = ilwis.do(op, *fixtures.resolve(case))
    actual = NORMALIZE.get(op, lambda s: s)(snapshot.snapshot(result))
    path = os.path.join(GOLDEN, '%s__%d.json' % (_ident(op), index))
    if not os.path.exists(path):
        os.makedirs(GOLDEN, exist_ok=True)
        snapshot.save(path, actual)
        test.skipTest('new golden written, check it: ' + os.path.relpath(path, HERE))
    difference = snapshot.firstDifference(snapshot.load(path), actual)
    if difference and UPDATE:
        snapshot.save(path, actual)
        test.skipTest('golden updated: ' + difference)
    test.assertIsNone(difference, 'result differs from %s' % os.path.relpath(path, HERE))


# Tests to leave out because they crash the process: those in known_crashes.txt (kept up to date by
# run_operation_tests.py, which retries them) and those in ILWIS_SKIP_TESTS.
SKIPPED = set(filter(None, os.environ.get('ILWIS_SKIP_TESTS', '').split(',')))
if os.environ.get('ILWIS_RETRY_CRASHES') != '1' and os.path.exists(os.path.join(HERE, 'known_crashes.txt')):
    with open(os.path.join(HERE, 'known_crashes.txt')) as _f:
        SKIPPED |= {l.strip() for l in _f if l.strip() and not l.startswith('#')}


def _makeTest(op, index, case):
    def test(self):
        if self._testMethodName in SKIPPED:
            self.skipTest('crashed the process in an earlier run')
        if case is None:
            self.skipTest('no cases (deliberately untested)')
        _runCase(self, op, index, case)
    test.__doc__ = '%s%r' % (op, case)   # shown by unittest -v
    return test


def _invalidCase(op, cases):
    for case in cases or []:
        if fixtures.hasTodo(case):
            continue
        for k, a in enumerate(case):
            if isinstance(a, fixtures.Fixture) and a.name in fixtures.DATA_INPUTS:
                return case[:k] + (MISSING % _ident(op),) + case[k + 1:]
    return None


def _makeInvalidTest(op, case):
    def test(self):
        if self._testMethodName in SKIPPED:
            self.skipTest('crashed the process in an earlier run')
        with self.assertRaises(ILWIS_ERRORS, msg='%s%r should refuse invalid input' % (op, case)):
            ilwis.do(op, *fixtures.resolve(case))
    return test


class TestOperations(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.workingDir = tempfile.mkdtemp(prefix='ilwistest_')
        ilwis.Engine.setWorkingCatalog(cls.workingDir.replace(os.sep, '/'))


# one test per case, so a case that crashes the process only takes itself out
for _op, _cases in CASES.items():
    for _i, _case in enumerate(_cases or [None]):
        setattr(TestOperations, 'test_%s__%d' % (_ident(_op), _i), _makeTest(_op, _i, _case))
    _bad = _invalidCase(_op, _cases)
    if _bad is not None and _op not in NO_INPUT_CHECK:
        setattr(TestOperations, 'test_%s__invalid' % _ident(_op), _makeInvalidTest(_op, _bad))


if __name__ == '__main__':
    unittest.main()
