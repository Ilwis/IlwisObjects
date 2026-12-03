# Runs all tests while recording which ilwis API functions and operations they call, and writes
# coverage_report.md: the operations in the C++ sources that are not in the package (and why), the
# operations no test runs, the syntax variants no test calls, the operations whose golden files only
# record the kind of result, and per class the methods no test calls.
#   python coverage_report.py            run the tests, then report
#   python coverage_report.py --no-run   report from the apicoverage.json of the last run
import glob
import inspect
import json
import os
import re
import subprocess
import sys

import localpackage  # noqa: F401  (before ilwis)
import ilwis
import fixtures
import opinventory
from operation_cases import CASES

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'apicoverage.json')
REPORT = os.path.join(HERE, 'coverage_report.md')

# SWIG plumbing, not API
IGNORED = {'__init__', '__repr__', '__setattr__', '__getattr__', '__del__', '__swig_destroy__',
           'thisown', '<lambda>'}


def apiFunctions():
    """{qualified name: first line} of the public functions in ilwis/__init__.py."""
    out = {}

    def add(name, fn):
        fn = getattr(fn, '__func__', fn)          # staticmethod
        code = getattr(fn, '__code__', None)
        if code and code.co_filename.replace('\\', '/').endswith('/ilwis/__init__.py'):
            out[name] = code.co_firstlineno

    for name, obj in vars(ilwis).items():
        if name.startswith('_'):
            continue
        if inspect.isclass(obj) and obj.__module__ == 'ilwis':
            for m, fn in vars(obj).items():
                if m in IGNORED or (m.startswith('_') and not (m.startswith('__') and m.endswith('__'))):
                    continue
                add(obj.__name__ + '.' + m, fn)
            init = vars(obj).get('__init__')
            if init is not None:
                add(obj.__name__ + '()', init)  # the constructor
        elif inspect.isfunction(obj):
            add(name, obj)
    return out


def runTests():
    if os.path.exists(DATA):
        os.remove(DATA)
    env = dict(os.environ, ILWIS_API_COVERAGE=DATA)
    for cmd in (['main_test.py'], ['run_operation_tests.py']):
        print('running', *cmd, flush=True)
        subprocess.run([sys.executable] + cmd, cwd=HERE, env=env,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def syntaxArgs(syntax):
    """(min, max) number of arguments of a syntax such as 'op(a, b[, c])'; None when it can't be read."""
    m = re.match(r'^\s*[\w.]+\s*\((.*)\)\s*$', syntax)
    if not m:
        return None
    inner = m.group(1)

    def count(text):
        return len([p for p in text.split(',') if p.strip()])
    required = inner
    while re.search(r'\[[^\[\]]*\]', required):
        required = re.sub(r'\[[^\[\]]*\]', '', required)
    return count(required), count(inner.replace('[', ',').replace(']', ''))


def variantGaps(ops, calls):
    """Of operations with several syntax variants (overloads): ([(op, variant)] that no ilwis.do call
    matches by its number of arguments, [(op, variant)] whose syntax can't be read)."""
    argcs = {}
    for op, n in calls:
        argcs.setdefault(op.lower(), set()).add(n)
    gaps, unclear = [], []
    for op in ops:
        variants = [v.strip().replace('ilwis://operations/', '') for v in
                    ilwis.operationMetaData(op, 'syntax').split(';') if v.strip()]
        if len(variants) < 2 or op.lower() not in argcs:
            continue
        for v in variants:
            r = syntaxArgs(v)
            if r is None:
                unclear.append((op, v))
            elif not any(r[0] <= n <= r[1] for n in argcs[op.lower()]):
                gaps.append((op, v))
    return gaps, unclear


def weakGoldens():
    """Operations whose golden files all record only the kind of result ({"type": ...})."""
    byOp = {}
    for path in glob.glob(os.path.join(HERE, 'golden', '*.json')):
        with open(path) as f:
            data = json.load(f)
        op = os.path.basename(path).rsplit('__', 1)[0]
        byOp.setdefault(op, []).append(set(data) == {'type'})
    return sorted((op for op, kinds in byOp.items() if all(kinds)), key=str.lower)


def inScope(o):
    return o['registered'] and o['built'] is not False and o['shipped'] is not False


def sourceSection(inventory, ops):
    """Report lines comparing the operations of the C++ sources (opinventory.py) with the package."""
    loaded = {op.lower() for op in ops}
    live = {}
    for o in inventory:
        if inScope(o):
            live.setdefault(o['name'].lower(), set()).add(o['project'])
    lines = ['## Operations in the C++ sources', '',
             'From opinventory.py: every class with a createMetadata() naming ilwis://operations/<name>, '
             'outside core and the projects ' + ', '.join(sorted(opinventory.IGNORED)) + '. '
             'In scope are the registered operations of the .pro files of the plugins in the package.', '']
    absent = sorted({n for n in live if n not in loaded})
    lines += ['### In scope, but not in the package (%d)' % len(absent), '']
    lines += ['- ' + n for n in absent] or ['none']
    lines.append('')
    # out of scope for now: a commented out registration means the operation isn't finished yet;
    # sources missing from a .pro and plugins that aren't shipped are left out for the moment
    out = [o for o in inventory if not inScope(o) and o['name'].lower() not in loaded]
    reasons = [('not finished (registration commented out)', lambda o: not o['registered']),
               ('not in the .pro', lambda o: o['built'] is False),
               ('plugin not in the package', lambda o: o['shipped'] is False)]
    lines += ['### Out of scope for now (%d)' % len({o['name'].lower() for o in out}), '']
    done = set()
    for title, test in reasons:
        group = [o for o in out if id(o) not in done and test(o)]
        done.update(id(o) for o in group)
        if group:
            names = sorted({'%s (%s)' % (o['name'], o['project']) for o in group}, key=str.lower)
            lines.append('- %s: %s' % (title, ', '.join(names)))
    lines.append('')
    double = sorted((n, p) for n, p in live.items() if len(p) > 1)
    if double:
        lines += ['### Operations implemented in more than one plugin (which one runs is not defined)', '']
        lines += ['- %s: %s' % (n, ', '.join(sorted(p))) for n, p in double] + ['']
    return lines


def main():
    if '--no-run' not in sys.argv[1:]:
        runTests()
    with open(DATA) as f:
        data = json.load(f)
    called = set(data['lines'])
    ran = set(data['operations'])
    calls = [tuple(c) for c in data.get('calls', [])]

    functions = apiFunctions()
    byClass = {}
    for name, line in functions.items():
        cls = name.split('.')[0] if '.' in name else ('(module)' if not name.endswith('()') else name[:-2])
        byClass.setdefault(cls, []).append((name, line in called))

    ops = sorted(set(ilwis.operations()), key=str.lower)
    untestedOps = [op for op in ops if op not in ran]
    todo = sorted(op for op, cases in CASES.items() if any(fixtures.hasTodo(c) for c in cases or []))  # None: deliberately untested
    packageDir = os.path.dirname(os.path.dirname(os.path.abspath(ilwis.__file__)))
    inventory = opinventory.scan(packageDir)
    gaps, unclear = variantGaps(ops, calls)
    weak = weakGoldens()

    def row(label, covered, total):
        return '| %s | %d | %d | %d%% |' % (label, covered, total, 100 * covered // max(1, total))

    nCalled = sum(1 for line in functions.values() if line in called)
    nRun = len(ops) - len(untestedOps)
    lines = ['# ilwis Python API test coverage', '',
             '| | covered | total | |', '|---|---:|---:|---:|',
             row('operations in the package', nRun, len(ops)),
             row('API functions', nCalled, len(functions)),
             '', 'Generated by coverage_report.py. An operation counts as run when a test called '
             'ilwis.do with it, whether or not that succeeded.', '',
             '## Operations no test runs (%d)' % len(untestedOps), '']
    lines += ['- ' + op + (' (case has TODO arguments)' if op in todo else '') for op in untestedOps]
    lines += ['', '## Syntax variants no test calls (%d)' % len(gaps), '',
              'Of operations with several syntaxes (overloads): the variants whose number of arguments no '
              'ilwis.do call had. Variants with the same count as another one are not told apart, and '
              'parameter types (e.g. raster|number) are not checked.', '']
    lines += ['- %s: `%s`' % g for g in gaps]
    if unclear:
        lines += ['', "Variants whose syntax can't be read:", '']
        lines += ['- %s: `%s`' % u for u in unclear]
    lines += ['', '## Operations whose golden files only record the kind of result (%d)' % len(weak), '',
              'Their cases only check that the operation ran and what kind of object came back '
              '(operations without a result, or with one python has no class for, such as representations).', '',
              ', '.join(weak), '']
    lines += sourceSection(inventory, ops)
    lines += ['## API functions no test calls, per class', '',
              '| class | covered | not called |', '|---|---:|---|']
    for cls in sorted(byClass, key=str.lower):
        entries = byClass[cls]
        missing = sorted(n.split('.', 1)[-1] for n, ok in entries if not ok)
        lines.append('| %s | %d/%d | %s |' % (cls, len(entries) - len(missing), len(entries), ', '.join(missing)))
    with open(REPORT, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines[2:6]))
    print('written to', REPORT)


if __name__ == '__main__':
    main()
