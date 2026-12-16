"""Certify the last seven moment rates directly at z=8000 from their bands."""
from fractions import Fraction as Q
from pathlib import Path
import sys, json
if not __debug__:
    raise RuntimeError("Enable assertions")
paper = Path(__file__).resolve().parent
cert = paper.parent / "certificates"
trim = cert / "related_work" / "switching" / "trim"
prof = cert / "sign_profiles"
sys.path.insert(0,str(trim.parent/"soft_jump"/"audit2997"))
from budget import log_interval
z = 8000

def ceil(x,d=10**20):
    return Q(-(-x*d//1),d)

def read(p):
    return json.loads(p.read_text())

def verify(tag, wanted):
    terminal = tag in ("S5","S7")
    if terminal:
        inp = read(prof/(tag+".json"))
        _, head, g, *f = inp["source"]
        head,g = head.split(),g.split()
    else:
        inp = read(trim/(tag.split("_")[0]+".base"))
        head,g = inp["header"],inp["g"]
        f = (prof/"bands27.txt").read_text().splitlines()
        if "_" in tag:
            inp = read(trim/(tag+".row"))
    q,n,_,B,d,rho,_,U,*_ = map(Q,head)
    q,n,r = int(q),int(n),inp["r"]
    g = list(map(Q,g))
    Z = 1+(B-1)*d
    beta = B/Z
    A = r*rho/beta**(q+1)
    assert 1<A and r>1 and len(f)==len(g)==n
    M,D = [],[]
    for i,row in enumerate(f):
        caps,low = [],[]
        for j,frac in enumerate(map(Q,row.split())):
            h = (Z*g[i]/g[j]-1)/(B-1)
            l = (Z*g[i]/g[j+1]-1)/(B-1) if j+1<n else Q(0)
            assert 0<=l<h<1/(beta*g[j]/g[i])<1 and 0<frac<=1
            density = U*frac/g[i]
            C = (1-l)/((B-1)*(1-h))
            factor = 1+2*C/(z-2)+2*C*C/((z-2)*(z-3))
            caps.append(ceil(density*(h-l)))
            low.append(ceil(density*(1-h)*factor/(B-1)))
        assert len(caps)==n and sum(caps)>=1
        M.append(caps)
        D.append(low)
    def high(v):
        order = sorted(range(n),key=v.__getitem__,reverse=True)
        out = []
        for row in M:
            rem,total = Q(1),Q(0)
            for j in order:
                t = min(rem,row[j])
                total += t*v[j]
                rem -= t
            assert rem==0
            out.append(total)
        return out
    def low(v):
        return [sum(a*b for a,b in zip(row,v,strict=True)) for row in D]
    def ratio(u,v):
        return max(a/b for a,b in zip(u,v,strict=True))
    one = [Q(1)]*n
    if terminal:
        x = one
        for _ in range(32):
            y = low(x)
            x = [ceil(a/max(y)) for a in y]
        L = ceil(ratio(low(x),x))
        c = [a/L for a in low(one)]
        t = ratio(low(c),x)/L
        last = [a*t for a in x]
        b = list(map(max,high(c),high(last)))
        vectors = [one,b,c,last]
    else:
        y = low(one)
        x = y
        for _ in range(24):
            h = max(max(high(x)),ratio(low(x),x))-Q(".06")
            x = [max(a,ceil(b/h)) for a,b in zip(y,low(x),strict=True)]
        L = ceil(max(max(high(x)),ratio(low(x),x)))
        c = [a/L for a in x]
        vectors = [one,one,c,c]
    assert 0<L<z-1 and B**z*L>=z-1 and min(map(min,vectors))>0
    for i,op,scale in ((0,high,Q(1)),(1,low,L)):
        for j in range(2):
            for k in range(2):
                assert ratio(op(vectors[2*j+k]),vectors[2*i+j])<=scale
    cost = (log_interval(B/Z**2)[0]/2+
            (log_interval((z-1)/L)[0]/2-log_interval(A)[1])/z)/log_interval(Q(r))[1]
    print(tag, "L", L, "margin in 1e-12 units", (cost-wanted)*10**12//1, flush=True)
    assert cost>=wanted

if __name__=="__main__":
    for line in (paper/"rows.tex").read_text().splitlines()[-7:]:
        name, _, wanted, _ = line.split(" & ")
        verify(name.replace("\\_","_"),Q(wanted))
