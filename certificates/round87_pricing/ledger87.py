"""Rebuild the inherited schedule, then check the independent RAM budget."""
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'related_work'/'cascade'))
with redirect_stdout(StringIO()):
    import priced as a
    with a.patch.object(a.prev,'enhance',a.speed):
        T, crit, _ = a.prev.ledger(a.w.ks[:-1], True)
    assert a.certify(20) == F("0.050738052515")
    assert a.certify(21) == F("0.050762163655")

def fmt(x):
    return f"{float(x):.10f}"


assert crit < T == F("28.70257390")
nu = F(1, 10**7)
unit = T-4
X = unit-5-2*nu
depth = F("12.264")
mu = F("8.265")
assert 11/F(".897") < depth < mu+4
print("inherited", fmt(T), "unit", fmt(unit), "last width", fmt(X))
print("prefix service per axis <", fmt(unit-depth-2), "using", 4+6)
print("root exponent threshold for <27",fmt(27-unit))
for p in (F(2), F("2.29"), F(3), F(4)):
    costs = {
        'long tree': p+unit,
        'setup': F(26),
        'raw archive remap': X+p+2+3,
        'archive merge': X+p+2+2,
        'source transfer once': p+2+mu+10,
        'source reevaluation': p+2+mu+2+4,
        'dyadic static trees': p+p+2+mu+4,
        'pilot and quantiles': p+depth+2+4+6,
        'campaign closure': p+depth+2+4,
        'LP kernel overhead': F(9)
    }
    assert max(costs.values()) == p + unit
    print("p",fmt(p),"total",fmt(p+unit),"next",fmt(max(v for k,v in costs.items() if k!='long tree')))
    if p == 2:
        for k,v in costs.items():
            print(" ",k,fmt(v))
assert 2+unit<27 and 3+unit<28
print("PASS: arithmetic only; the uncovered-bit bound is a separate assumption")
