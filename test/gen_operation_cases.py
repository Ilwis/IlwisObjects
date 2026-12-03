# Adds a case entry to operation_cases.py for every ILWIS operation that has none yet, with the
# arguments filled in as far as the operation's metadata allows. Arguments it can't guess become
# TODO('...'); test_80_operations.py skips those cases until they are filled in by hand.
# Existing entries are never changed, so the file can be edited freely and this run again after
# operations were added:
#   python gen_operation_cases.py
import os
import re

import localpackage  # noqa: F401  (before ilwis)
import ilwis

HERE = os.path.dirname(os.path.abspath(__file__))
CASEFILE = os.path.join(HERE, 'operation_cases.py')

HEADER = '''# Arguments for the data-driven operation tests (test_80_operations.py): per operation a list of
# cases, each a tuple of the arguments for ilwis.do(operation, *args).
#   F.<name>   a fresh test object, see fixtures.FACTORIES (numraster, table, features, ...)
#   TODO(...)  an argument still to fill in; the case is skipped until then
# Entries were first made by gen_operation_cases.py, which only appends operations that are missing,
# so edit them freely. Remove a case to drop it; an empty list marks an operation as deliberately
# untested (say why in a comment).
from fixtures import F, TODO

CASES = {}
'''

INTTYPES = ('signedbyte', 'byte', 'uint16', 'int16', 'uint32', 'int32', 'uint64', 'int64')


def syntaxVariants(op):
    """The syntax strings of the operation (one per overload), without the url prefix."""
    out = []
    for s in ilwis.operationMetaData(op, 'syntax').split(';'):
        s = s.strip()
        s = re.sub(r'^ilwis://operations/', '', s)
        if s:
            out.append(s)
    return out


def syntaxParams(syntax):
    m = re.search(r'\((.*)\)\s*$', syntax)
    if not m or not m.group(1).strip():
        return []
    return [p.strip() for p in m.group(1).split(',')]


def choice(param):
    """For 'name=!a|b|c' the default choice (marked with !) or else the first one."""
    if '=' not in param:
        return None
    options = [o.strip() for o in param.split('=', 1)[1].split('|') if o.strip()]
    for o in options:
        if o.startswith('!'):
            return o[1:]
    return options[0] if options else None


def fromType(types, param):
    """Python source for an argument of the given metadata types (e.g. 'rastercoverage or int32')."""
    t = [x.strip() for x in types.split(' or ')]
    if len(t) > 12:
        return "TODO(%r)" % param                        # accepts nearly anything
    if 'rastercoverage' in t:
        return 'F.numraster'
    if 'table' in t:
        return 'F.table'
    if any(x in t for x in ('pointcoverage', 'linecoverage', 'polygoncoverage')):
        return 'F.features'
    if 'georeference' in t:
        return 'F.georef'
    if 'conventionalcoordinatesystem' in t or 'boundsonlycoordinatesystem' in t:
        return 'F.csy'
    if 'numericdomain' in t or 'itemdomain' in t:
        return 'F.numdomain'
    if t[0] == 'bool':
        return 'True'
    if t[0] in INTTYPES:
        return '3'
    if t[0] in ('real32', 'real64'):
        return '1.0'
    if 'string' in t:
        c = choice(param)
        return repr(c) if c is not None else "TODO(%r)" % param
    return "TODO(%r)" % param


def fromName(param):
    """Guess for an overloaded operation, where only the syntax text is known."""
    c = choice(param)
    if c is not None:
        return repr(c)
    p = param.lower()
    if 'expression' in p:
        return "TODO(%r)" % param
    if 'raster' in p or 'gridcoverage' in p:
        return 'F.numraster'
    if 'column' in p:
        return "'ints'"
    if 'table' in p:
        return 'F.table'
    if 'coverage' in p or 'feature' in p:
        return 'F.features'
    if 'number' in p or 'value' in p:
        return '1.0'
    return "TODO(%r)" % param


def cases(op):
    """(comment lines, list of argument-source lists) for the operation."""
    variants = syntaxVariants(op)
    md = ilwis.operationMetaData
    comments = ['# ' + s for s in variants]
    if len(variants) == 1:
        params = syntaxParams(variants[0])
        try:
            n = int(md(op, 'inparameters').split('|')[-1])
        except ValueError:
            n = len(params)
        args = []
        for i in range(1, n + 1):
            types = md(op, 'input', i, 'type')
            name = md(op, 'input', i, 'name')
            param = params[i - 1] if i - 1 < len(params) else name
            comments.append('#   %d %s: %s' % (i, name, types))
            args.append(fromType(types, param) if types and types != '?' else fromName(param))
        return comments, [args]
    return comments, [[fromName(p) for p in syntaxParams(v)] for v in variants]


def block(op):
    comments, allArgs = cases(op)
    lines = comments + ['CASES[%r] = [' % op]
    for args in allArgs:
        lines.append('    (%s%s),' % (', '.join(args), ',' if len(args) == 1 else ''))
    lines.append(']')
    return '\n'.join(lines) + '\n'


def main():
    existing = {}
    if os.path.exists(CASEFILE):
        scope = {}
        with open(CASEFILE) as f:
            exec(compile(f.read(), CASEFILE, 'exec'), scope)
        existing = scope['CASES']
    else:
        with open(CASEFILE, 'w') as f:
            f.write(HEADER)
    new = [op for op in sorted(set(ilwis.operations()), key=str.lower) if op not in existing]
    with open(CASEFILE, 'a') as f:
        for op in new:
            f.write('\n' + block(op))
    print('%d operations added to %s' % (len(new), CASEFILE))


if __name__ == '__main__':
    main()
