# Inventory of the ILWIS operations in the C++ sources: every class with a createMetadata() that names an
# "ilwis://operations/<name>" url. Per class: its project (top folder), the syntax (setSyntax), the in
# parameter types (addInParameter), whether REGISTER_OPERATION(class) is active, whether its .cpp is in the
# project's .pro (built) and whether the project's plugin is in the ilwis package (shipped).
# Used by coverage_report.py; run on its own to print the inventory:
#   python opinventory.py
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                     # the qtwrapper tree
SKIPDIRS = {'build', 'test', 'pythonapi', '.git'}
# projects outside the scope of the python package (see the memory note on ignored projects)
IGNORED = {'ilwiscoreui', 'charts', 'geodrawer', 'httpserver', 'desktopclient'}


def _bodies(text):
    """(class, has arguments, body) of every X::createMetadata(...) definition."""
    for m in re.finditer(r'\b(\w+)::createMetadata\s*\(([^)]*)\)\s*\{', text):
        i, depth = m.end(), 1
        while depth and i < len(text):
            depth += {'{': 1, '}': -1}.get(text[i], 0)
            i += 1
        yield m.group(1), bool(m.group(2).strip()), text[m.end():i - 1]


def _literal(code):
    return ''.join(re.findall(r'"((?:[^"\\]|\\.)*)"', code))


def _proSources():
    """{lowercase project folder: set of lowercase .cpp paths listed in <project>.pro}"""
    out = {}
    for f in os.listdir(ROOT):
        if f.endswith('.pro'):
            text = open(os.path.join(ROOT, f), encoding='utf-8', errors='replace').read()
            paths = re.findall(r'[\w./-]+\.cpp', text.replace('\\', '/'))
            out[f[:-4].lower()] = {re.sub(r'^(\./)+', '', p).lower() for p in paths}
    return out


def _shipped(packageDir):
    ext = os.path.join(packageDir, 'ilwis', 'extensions') if packageDir else ''
    return {d.lower() for d in os.listdir(ext)} if ext and os.path.isdir(ext) else None


def scan(packageDir=None):
    """List of dicts: cls, name, project, file, syntax, params [(index, types)], registered, built, shipped
    (built/shipped are None when unknown: a project without .pro / no package dir given)."""
    pros = _proSources()
    shipped = _shipped(packageDir)
    sources = {}
    for d, dirs, files in os.walk(ROOT):
        dirs[:] = [x for x in dirs if x not in SKIPDIRS]
        for f in files:
            if f.endswith('.cpp'):
                path = os.path.join(d, f)
                rel = os.path.relpath(path, ROOT).replace(os.sep, '/')
                sources[rel] = open(path, encoding='utf-8', errors='replace').read()
    # REGISTER_OPERATION(X) in its own .cpp, or commandhandler()->addOperation(X::createMetadata(), ...) in
    # the module; lines commented out with // don't count
    registered = {}
    for rel, text in sources.items():
        found = re.findall(r'^[ \t]*REGISTER_OPERATION\s*\(\s*(\w+)\s*\)', text, re.M)
        found += re.findall(r'^[ \t]*\w[^\n]*?addOperation\s*\(\s*(\w+)::createMetadata', text, re.M)
        registered.setdefault(rel.split('/')[0], set()).update(found)
    out = []
    for rel, text in sources.items():
        project = rel.split('/')[0]
        if project in IGNORED or project == 'core':
            continue
        pro = pros.get(project.lower())
        for cls, isBase, body in _bodies(text):
            names = sorted(set(re.findall(r'ilwis://operations/(\w+)', body)))
            if isBase or not names:       # shared helper of several operations, not one itself
                continue
            syntax = [_literal(x) for x in re.findall(r'setSyntax\s*\((.*?)\)\s*;', body, re.S)]
            params = [(int(i), ' '.join(t.split()))
                      for i, t in re.findall(r'addInParameter\s*\(\s*(\d+)\s*,\s*([^,]+),', body)]
            for name in names:
                out.append(dict(cls=cls, name=name, project=project, file=rel,
                                syntax=syntax[0] if syntax else '', params=params,
                                registered=cls in registered.get(project, ()),
                                built=None if pro is None else rel.lower() in pro,
                                shipped=None if shipped is None else project.lower() in shipped))
    return sorted(out, key=lambda o: (o['project'].lower(), o['name'].lower(), o['cls']))


def main():
    for o in scan(os.environ.get('ILWIS_PACKAGE_DIR')):
        flags = ''.join(c if v else '-' for c, v in (('R', o['registered']), ('B', o['built']), ('S', o['shipped'])))
        print('%-3s %-18s %-32s %s' % (flags, o['project'], o['name'], o['syntax']))


if __name__ == '__main__':
    main()
