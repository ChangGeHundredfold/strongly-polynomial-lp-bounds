"""Recompute the 79-state marked charges from the unaggregated row data."""
import sys
from pathlib import Path
import json
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
root = here.parent / "certificates"
sys.path[:0] = [str(here), str(root / "related_work" / "renewal")]
import model as v
import envelopes as env

def band(i, j):
    lo, hi, b, f = v.band(i, j)
    assert b * (1 + (v.B - 1) * hi) == v.B and hi*b < 1
    return lo, hi, b, f, (1/b-lo)/(1-lo)

def main():
    rec = json.loads((root / "round72_pricing" / "marked.json").read_text())
    assert v.N == 79 and v.rho == Q(".94") and v.g[0] == 1
    assert all(a < b for a, b in zip(v.g, v.g[1:]))
    assert rec["cap"] == 109100 and list(map(Q,rec["T"])) == v.T
    h = Q("1.045224")
    ratios = [v.T[k]/v.T[k+1] for k in range(5)]
    c = [1+(1-r)*(h-1) for r in ratios] + [h]
    assert c == sorted(c) and c[0] == 1 and v.T == sorted(v.T)
    factors = [a**(6-k) for k,a in enumerate(c)] + [Q(1)]
    assert list(map(Q,rec["C"])) == factors
    o = op = Q(0)
    for i in range(v.N):
        for j in range(v.N):
            _, _, b, _, _ = band(i, j)
            val = max(v.M[j]/v.T[k]/b**(6-k) for k in range(7))
            o = max(o, val)
            op = max(op, val*v.F[i][j])
    # Only the first positive-part estimate uses the enlarged mark coefficients.
    adjusted = [t/a for t,a in zip(v.T, factors, strict=True)]
    old9 = json.loads((root / "round71_sign" / "full.cache").read_text())
    old12 = json.loads((root / "round71_pricing" / "profile.json").read_text())["tab"]
    cases = {
        "marked": (109100, adjusted, 12, Q(9,8), 4, 6, 19, rec["tab"]),
        "base9": (111339, v.T, 9, Q(23,20), 3, 5, 18, old9),
        "base12": (111339, v.T, 12, Q(9,8), 4, 6, 19, old12),
    }
    for name in sys.argv[1:] or cases:
        r, marks, depth, ratio, mesh, extra, digits, target = cases[name]
        print("Computing 49 x 79 charges for", name, flush=True)
        tab = env.bound(6,r,v.N,band,v.F,v.M,marks,o,op,v.x,v.rho,
                        v.g,v.U,depth=depth,parts=2,ratio=ratio,mesh=mesh,extra=extra)
        rounded = [[-(-x*10**digits//1) for x in row] for row in tab]
        assert len(tab) == 49 and all(len(row) == 79 for row in tab)
        assert rounded == target, name
        print("PASS: regenerated 3,871 entries including the tail bucket for", name, flush=True)

if __name__ == "__main__":
    main()
