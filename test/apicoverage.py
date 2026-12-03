# Records which functions of the ilwis package (the SWIG proxies in ilwis/__init__.py) and which
# operations (ilwis.do) a test run calls. Active when ILWIS_API_COVERAGE names a data file;
# localpackage.py starts it. Several runs add to the same file. coverage_report.py reads it.
import atexit
import json
import os
import sys

_lines = set()        # first line numbers of the called functions in ilwis/__init__.py
_operations = set()
_calls = set()        # (operation, number of arguments) of every ilwis.do call


def _isIlwisInit(filename):
    f = filename.replace('\\', '/')
    return f.endswith('/ilwis/__init__.py')


def _profile(frame, event, arg):
    if event != 'call':
        return
    code = frame.f_code
    if not _isIlwisInit(code.co_filename):
        return
    _lines.add(code.co_firstlineno)
    if code.co_name == 'do':
        op = frame.f_locals.get('operation')
        if op:
            _operations.add(str(op))
            args = [frame.f_locals.get('arg%d' % i, '') for i in range(1, 10)]
            argc = max([i + 1 for i, a in enumerate(args) if not (isinstance(a, str) and a == '')] or [0])
            _calls.add((str(op), argc))


def _save(path):
    sys.setprofile(None)
    data = {'lines': [], 'operations': [], 'calls': []}
    if os.path.exists(path):
        with open(path) as f:
            data = json.load(f)
    data['lines'] = sorted(set(data['lines']) | _lines)
    data['operations'] = sorted(set(data['operations']) | _operations)
    data['calls'] = sorted({tuple(c) for c in data.get('calls', [])} | _calls)
    with open(path, 'w') as f:
        json.dump(data, f)


def start(path):
    sys.setprofile(_profile)
    atexit.register(_save, path)
