"""Exact checks for the signed search. Run from the repository root."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
from random import Random
from itertools import product
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parents[1]
cert = root / "certificates"
sys.path.insert(0, str(cert/"related_work/switching/trim"))
from fee import restrict, lift
sys.path.insert(0, str(cert/"related_work/deterministic30"))
import test_align

rows = json.loads((cert/"signed_rows.json").read_text())
base = json.loads((cert/"round70_sign/p0.json").read_text())
for k in range(12,25):
    folder = "round71_pricing" if k in (12,16) else "related_work/switching/boost"
    row = json.loads((cert/folder/f"shrink_{k}.json").read_text())
    rows.append(dict(row,real=base["b"],real_scale=base["scale"]))
schedule = (root/"paper/rows.tex").read_text().splitlines()[:18]
assert [r["k"] for r in rows] == list(range(7,25))
for obj, line in zip(rows,reversed(schedule),strict=True):
    k = obj["k"]
    tag, price, rate, width = line.strip("\\").split(" & ")
    tag = tag.replace("\\_", "_")
    expected = {7:"c7",8:"c7_8",9:"c9",10:"t10",11:"t10_11"}.get(k,str(k))
    assert tag == expected and int(price) == k
    origin = tag.split("_")[0] if k<12 else "shrink"
    assert obj["origin"] == origin
    assert F(width)+4+k+F("0.0000002")==F("28.70257390")
    u = [F(v,obj["scale"]) for v in obj["u"]]
    real = [F(v,obj["real_scale"]) for v in obj["real"]]
    w = real[:6]
    psi = real[7]+2*real[6]
    assert len(u)==k and sum(w)==1
    assert 0<psi<min(sum(w[:j]) for j in range(1,7))
    src = cert/("round68_pricing" if k<12 else "round70_sign")
    header = (src/(origin+".txt")).read_text().splitlines()[1].split()
    assert F(header[6])*16*(sum(map(abs,w))+psi)<1
    assert min(sum(u[:j]) for j in range(1,k+1))>0
    assert sum(map(abs,u))<32 and u[-1]>0
    deriv = [k*(k-1)*(x-y) for x,y in zip(u,u[1:])]
    assert min(min(restrict(deriv,i,80)) for i in range(80))>0
    coeff = []
    for j in range(k):
        coeff.append(u[-1-j]-sum(comb(j,i)*coeff[i] for i in range(j)))
    assert all(sum(comb(j,i)*coeff[i] for i in range(j+1))==u[-j-1] for j in range(k))
    assert 1+sum(comb(k,i+1)*abs(c) for i,c in enumerate(coeff))<2**52
    err = [x-k*y for x,y in zip(lift([6*v for v in w],k),u,strict=True)]
    n = obj["n"]
    total = peak = F(0)
    for i in range(n):
        for j,control in enumerate(restrict(err,i,n),1):
            total += abs(control)/(n*k)
            den = 1-F((k-j)*(n-i)**6+j*(n-i-1)**6,k*n**6)
            peak = max(peak,total/den)
    assert peak < psi
    assert peak < F(1+peak*10**10//1,10**10) < psi
    terms = [k, k-4+4, k-2+2, max(k-2,6)+1, 7]
    for c in (1,2):
        a = (k-c)//2
        b = k-c-a
        assert min(a,b)>=2
        terms.append(c+max(a+b,a+1,b+1))
    assert max(terms)==k
    print(tag, "service",max(terms),"fee slack >",int((psi-peak)*10**12),"/ 10^12")

assert -F(1,2)+2*F(1,64)+2*F(1,128)+F(1,64)+3*F(1,128)<-F(1,4)
assert (F(1,4)-F(1,16))**2>F(1,32)
# Exact feasibility oracle for the alignment dichotomy.
test_align.run()
# Compare greedy simultaneous coloring and direct matching constraints.
rng = Random(28702)
for trial in range(80):
    m,D = rng.randint(1,6),rng.randint(2,13)
    colors = 1 << (4*m*D-1).bit_length()
    used = {}
    for row in range(120):
        endpoints = []
        for side in range(2*m):
            v = (side,rng.randrange(7))
            while len(used.get(v,()))>=D:
                v=(side,v[1]+1)
            endpoints.append(v)
        lo,hi = 0,colors
        while hi-lo>1:
            mid = (hi+lo)//2
            count=sum(lo<=c<mid for v in endpoints for c in used.get(v,()))
            if count<mid-lo:
                hi=mid
            else:
                lo=mid
        for v in endpoints:
            assert lo not in used.setdefault(v,set())
            used[v].add(lo)

# Arbitrary correlated games. Compare a conditional rank count with
# the exact expected gradient, resolving ground ties and repeated names.
def order(values,names):
    return sorted((i for i,name in enumerate(names) if values[name]>0),
                  key=lambda i:(-values[names[i]],names[i],i))

for obj in rows:
    u = [F(v,obj["scale"]) for v in obj["u"]]
    for test in range(12):
        sign = (-1)**test
        names = [rng.randrange(3) for _ in u]
        B = 2+test%3
        vals = [[rng.randint(-3,3)-sign*j for j in range(B)] for _ in range(3)]
        direct = [F(0)]*3
        expected = [F(0)]*3
        for labels in product(range(B),repeat=3):
            values = [row[z] for row,z in zip(vals,labels)]
            for rank,i in enumerate(order(values,names)):
                direct[names[i]] -= sign*u[rank]
        for i in range(3):
            for x in vals[i]:
                if x<=0:
                    continue
                poly = [1]
                for j in range(3):
                    if i==j:
                        continue
                    c = sum((y,-j)>(x,-i) for y in vals[j])
                    r = names.count(j)
                    poly = [a*(B-c)+b*c for a,b in zip(poly+[0]*r,[0]*r+poly)]
                expected[i] -= sign*sum(n*sum(u[h:h+names.count(i)]) for h,n in enumerate(poly))
        assert direct == expected
print("PASS: 18 signed rows, alignment, 80 matching families, 216 exact field checks")
