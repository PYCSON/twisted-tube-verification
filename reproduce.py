"""Run from any directory with CPython 3.10+ and the standard library."""
from pathlib import Path
import subprocess
import sys
import hashlib
import ast
from difflib import unified_diff

base = Path(__file__).resolve().parent
if sys.version_info < (3,10) or not __debug__:
    raise SystemExit("Use Python 3.10 or later, without -O.")
for line in (base / 'SHA256SUMS').read_text(encoding='utf-8').splitlines():
    digest, name = line.split('  ',1)
    if hashlib.sha256((base / name).read_bytes()).hexdigest() != digest:
        raise SystemExit('File digest mismatch: ' + name)
print('File digests match', flush=True)
rows = (base / 'rows.txt').read_text(encoding='utf-8')
tree = ast.parse((base / 'verify.py').read_text(encoding='utf-8'))
table = next(node.value for node in tree.body if isinstance(node,ast.Assign)
             and isinstance(node.targets[0],ast.Name) and node.targets[0].id == 'rows')
assert isinstance(table,ast.Call) and isinstance(table.func,ast.Attribute)
assert table.func.attr == 'splitlines' and not table.args and not table.keywords
primary = ast.literal_eval(table.func.value).splitlines()
assert len(primary) == 14
assert [line.rstrip(chr(92)).split('&') for line in rows.splitlines()] == [
    [str(j)] + line.split() for j,line in enumerate(primary,1)]
print('All 14 parameter rows match verify.py',flush=True)
if len(sys.argv)>1:
    assert Path(sys.argv[1]).read_text(encoding='utf-8').count(rows)==1
    print('TeX table matches the input of the second computation',flush=True)
for module in ['verify','reference','profiles','paths','bernstein','other','band2','walks']:
    print('Running ' + module + '.py', flush=True)
    p = subprocess.run([sys.executable, '-I', '-B', str(base / (module + '.py'))],
                       capture_output=True, text=True, cwd=base)
    if p.returncode:
        print(p.stderr, file=sys.stderr)
        raise SystemExit(p.returncode)
    expected = (base / 'expected' / (module + '.txt')).read_text(encoding='utf-8')
    if p.stdout != expected:
        print(''.join(unified_diff(expected.splitlines(True), p.stdout.splitlines(True),
                                   fromfile='expected',tofile='obtained')))
        raise SystemExit('Output changed. Check interpreter and code.')
    print('Output matches ' + module,flush=True)
print('Completed six rational computations and two finite diagnostics.')
