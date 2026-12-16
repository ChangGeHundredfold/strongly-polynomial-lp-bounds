"""Check local rows, retention exponents, and finite quantile examples."""
from pathlib import Path
from fractions import Fraction as Q
import subprocess
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parents[1] / "certificates"
sys.path.insert(0, str(root / "related_work" / "cascade"))
import priced as a
book = a.prev.cbook
keys = sorted(a.w.ks[:-1], reverse=True)
assert keys == list(range(24, 11, -1))
a.ref.verify()
from fee import restrict
S = a.v.S
assert len(S)==7
derivative = [6*(y-x) for x,y in zip(S,S[1:])]
curvature = [5*(x-y) for x,y in zip(derivative,derivative[1:])]
for coeff in (derivative,curvature):
    assert all(min(restrict(coeff,j,100))>0 for j in range(19))
with a.patch.object(book, 'row', a.speed):
    tags, rows = book.plan(keys, True)
assert tags[:13] == keys and len(tags)==18
h = min(rows[t][2] for t in tags)
h7, h5 = rows['S7'][2], rows['S5'][2]
assert h >= Q('.897') and h7 >= Q('.844') and h5 >= Q('.785')
assert 0 < h5 < h7 < h < 1 and all(rows[t][2]<1 for t in tags)
nu = Q('0.0000001')
depths = [11/h, 1+(10-h7)/h, 2+(9-h7-h5)/h]
assert max(depths) < Q('12.264')
mu = max(depths)-4+nu
assert mu < Q('8.265')
assert max(26,16+mu,14+mu,8+mu+max(6,3+(6+mu)/2)) < Q('28.70257390')
for k in keys:
    line = (root.parent/"paper/calibrated_rows.tex").read_text().splitlines()[24-k]
    assert Q(int(line.strip("\\").split(" & ")[-1]),10**14)==a.w.increase(k)
    _,L=a.option(k,True)
    assert L in (20,21)
    print('selected', k, L, a.read(k,L)['r'])
print('Depth upper bounds',*[float(x) for x in depths],flush=True)
subprocess.run([sys.executable, '-B', '-X','utf8',str(root/'round73_sign'/'test_local.py')],check=True)
print('PASS: finite row, cost and quantile checks')
