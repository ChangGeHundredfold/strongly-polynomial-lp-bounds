"""Reconstruct calibrated signed numerator profiles. Standard library, exact arithmetic."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, lcm
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parents[1]
cert = root/"certificates"
profiles = cert/"sign_profiles"
trim = cert/"related_work/switching/trim"
sys.path[:0] = [str(cert/"round50_sign/frontier"), str(trim)]
from check import log_bounds, quad, up, down, split, diff, nonneg
from fee import restrict, lift, bern
sys.path.insert(0,str(trim.parent/"soft_jump/audit2997"))
from dual_check import from_state


def read(p):
    return json.loads(p.read_text())


def check_typeset(q,k,fee,gain):
    table = (root/"paper/calibrated_rows.tex").read_text().splitlines()
    schedule = (root/"paper/rows.tex").read_text().splitlines()
    assert len(table)==len(schedule)==20
    tag,a,b,f,g = table[24-k].strip("\\").split(" & ")
    assert tag==schedule[24-k].split(" & ")[0] and (int(a),int(b))==(q,k)
    assert Q(int(f),10**11)==fee and Q(int(g),10**14)==gain


def lower_log(x):
    assert x > 0
    return log_bounds(x)[0] if x >= 1 else -log_bounds(1/x)[1]


def bits(word, positions):
    return sum(((word >> pos) & 1) << i for i,pos in enumerate(positions))


@lru_cache(None)
def anchor_terms(a,j,b):
    assert 0 <= b < 2**a and j > 0 and a+2*j <= 6
    placements = list(combinations(range(a+j), j))
    terms = [[] for _ in range(64)]
    for A in combinations(range(6),a):
        rest = sorted(set(range(6))-set(A))
        words = [v for v in range(64) if bits(v,A)==b]
        def code(B):
            loc = sorted(A+B)
            return placements.index(tuple(loc.index(i) for i in B))*2**j
        for B in combinations(rest,j):
            i = code(B)
            for D in combinations(sorted(set(rest)-set(B)),j):
                h = code(D)
                for v in words:
                    terms[v].append((i+bits(v,B),h+bits(v,D)))
    count = comb(6,a)*comb(6-a,j)*comb(6-a-j,j)
    assert sum(map(len,terms)) == (64>>a)*count
    return terms,count


def folded(key, kind, losses):
    for line in (profiles/(key+kind+".sq")).read_text().splitlines():
        factor,a,j,b,*f = map(int,line.split())
        assert factor>0 and len(f)==comb(a+j,j)*2**j
        terms,count = anchor_terms(a,j,b)
        for v,row in enumerate(terms):
            losses[v] += Q(factor*sum(f[i]*f[h] for i,h in row),10**23*count)
    words = [-((-x*10**19)//1) for x in losses]
    for n in range(7,17):
        nxt = []
        for v in range(1<<n):
            total = sum(words[(v&((1<<i)-1))|((v>>(i+1))<<i)] for i in range(n))
            q,r = divmod(total,n-6)
            assert r==0
            nxt.append(q)
        words = nxt
    return Q(max(words),comb(16,6)*10**19)


def mark_loss(key,w,fee,eta,C,T,delta):
    A,B = [],[]
    for v in range(64):
        x = sum(y if v>>j&1 else -y for j,y in enumerate(w))-fee
        loss = [eta*x-C*x*x-lower_log(1+eta*t*x)/t for t in T]
        assert max(loss[:3])<=0
        a = max([Q(0)]+[loss[j]/delta**(6-j) for j in range(6)])
        A.append(a)
        B.append(loss[6]-a)
        for j in range(7):
            assert loss[j]<=a*delta**(6-j)+(B[-1] if j==6 else 0)
    a,b = folded(key,"A",A),folded(key,"B",B)
    assert min(a,b)>0
    return [a*delta**(6-j)+b*(j==6) for j in range(7)]


def patterns(n,lengths):
    for seq in combinations_with_replacement(range(len(lengths)),n):
        factor = factorial(n)
        for t,width in enumerate(lengths):
            count = seq.count(t)
            factor = factor//factorial(count)*width**count
        yield seq,factor


def tangent(w,fee,eta,C,knots,i,H=Q(".19"),round_loss=True):
    # Integral of a supporting affine functional at the alternating 0,2 anchor.
    assert knots[0]==0 and knots[-1]==1000
    lengths = diff(knots)
    assert min(lengths)>0
    den = lcm(*(x.denominator for x in w))
    weights = [int(x*den) for x in w]
    constant = Q(0)
    gradients = [[Q(0)]*6 for _ in lengths]
    for ell in range(min(len(w),i+1)):
        n = len(w)-ell
        prefix = 2*sum(w[:ell])-1-fee
        mix = comb(i,ell)*H**ell*(1-H)**(i-ell)
        # The constant is the full ordered off-diagonal sum at the anchor.
        cross = 0
        for seq,p in patterns(n,lengths):
            terms = [2*(t%2)*weights[ell+j] for j,t in enumerate(seq)]
            cross += p*(sum(terms)**2-sum(v*v for v in terms))
        constant += mix*C*Q(cross,den**2*1000**n)
        # Separate the linear, diagonal and off-diagonal parts of the derivative.
        for h in range(len(lengths)):
            sums = [[0]*6 for _ in range(3)]
            for seq,p in patterns(n-1,lengths):
                start = sum(t<h for t in seq)
                r = seq.count(h)
                full = sorted(seq+(h,))
                total = sum(2*(t%2)*weights[ell+j] for j,t in enumerate(full))
                for m in range(r+1):
                    v = weights[ell+start+m]
                    other = total-2*(h%2)*v
                    for t in range(m,m+6-r):
                        fac = p*comb(r,m)*comb(5-r,t-m)
                        sums[0][t] += fac*v
                        sums[1][t] += fac*v*v
                        sums[2][t] += fac*v*other
            for t,(a,b,c) in enumerate(zip(*sums)):
                scale = Q(n,1000**(n-1)*comb(5,t)*den)
                gradients[h][t] += mix*scale*((eta-2*C*prefix)*a-2*C*(b+c)/den)
    penalty = Q(0)
    for length,g in zip(lengths,gradients):
        neg = sum(max(-x,0) for j in range(64) for x in restrict(g,j,64))
        penalty += Q(2*length,1000*64*6)*neg
    return up(penalty-constant) if round_loss else penalty-constant


def reconstruct(key,w,fee,eta,T,delta,S,L):
    assert sum(w)==1 and 0<fee<min(sum(w[:i]) for i in range(1,7))
    assert T[:3]==[1]*3 and sorted(T)==T and T[-1]<16
    assert eta*T[-1]*(sum(map(abs,w))+fee)<1
    ratios = [-y/x for x,y in zip(w,w[1:])]+[Q(0)]
    assert min(ratios[:-1])>0 and sorted(ratios,reverse=True)==ratios
    C = quad(eta,Q(1),sum(map(abs,w))+fee)
    loss = mark_loss(key,w,fee,eta,C,T,delta)
    assert loss==L and min(L)>0 and sorted(L)==L, (key,"mark profile")
    raw = [2*sum(w[:i])-1-fee for i in range(7)]
    baseline = split([eta*x-C*x*x for x in raw],Q(19,100))[0]
    nodes = read(profiles/(key+".knots"))
    assert len(nodes)==7
    controls = [x-tangent(w,fee,eta,C,nodes[i],i) for i,x in enumerate(baseline)]
    target = split(S,Q(19,100))[0]
    assert controls==target,(key,"prefix controls",list(map(float,diff0(controls,target))))
    assert nonneg(diff(target)) and nonneg([-x for x in diff(diff(target))])
    assert max(target)<3
    print(key,"64 words x 7 marks, exact loss and prefix controls",flush=True)


def diff0(x,y):
    return [a-b for a,b in zip(x,y,strict=True)]


def calibrated(row,w,fee,eta,T,cap):
    k,n = row["k"],row["n"]
    u = [Q(v,row["scale"]) for v in row["u"]]
    assert len(u)==k
    diff0 = [v-k*y for v,y in zip(lift([6*x for x in w],k),u,strict=True)]
    peak = total = Q(0)
    for i in range(n):
        for j,v in enumerate(restrict(diff0,i,n),1):
            total += abs(v)/(k*n)
            den = 1-Q((k-j)*(n-i)**6+j*(n-i-1)**6,k*n**6)
            peak = max(peak,total/den)
    new = Q(1+(peak*10**10)//1,10**10) if k not in (7,9,10) else fee
    assert 0<peak<new<=fee
    guard = bern(T,max(cap))
    dividend = eta*(fee-new)/(1+eta*(sum(map(abs,w))+fee)*guard)
    gain = Q((dividend*10**14)//1,10**14)
    assert (gain>0)==(new<fee)
    return new,gain


def bands(base,header):
    q,n,r0,B,d,rho,eta,U,alpha,_,chi = map(Q,header)
    n = int(n)
    assert q==6 and n in (27,79)
    g = list(map(Q,base["gg" if n==79 else "g"]))
    assert g[0]==1 and len(g)==n and min(diff(g))>0
    Z = 1+(B-1)*d
    beta = B/Z
    cap = [(B-beta*v/g[-1])/(B-1) for v in g]
    if n==27:
        assert cap==list(map(Q,base["cap"])) and Q(base["x"])==rho/beta
        F = [list(map(Q,s.split())) for s in (profiles/"bands27.txt").read_text().splitlines()]
    else:
        F = [list(map(Q,s.split())) for s in (cert/"round69_pricing/nova.row").read_text().splitlines()[5:]]
    assert len(F)==n and all(len(row)==n for row in F)
    assert 0<min(cap)<=max(cap)<1
    def band(i,j):
        h = (Z*g[i]/g[j]-1)/(B-1)
        lo = (Z*g[i]/g[j+1]-1)/(B-1) if j+1<n else Q(0)
        b = beta*g[j]/g[i]
        assert 0<=lo<h<=Q(".19") and b>1 and b*h<=cap[j]
        assert 0<F[i][j]<=1 and b*(1+(B-1)*h)==B
        return lo,h,b,F[i][j]*U/g[i]
    for i in range(n):
        for j in range(n):
            band(i,j)
    return cap,band


def suffix_check(tag,base,w,fee,eta,T,S,L,gain,cap,band):
    branch = read(trim/(tag+".row")) if "_" in tag else base
    r = branch["r"]
    alpha = Q(branch["alpha"])
    assert 1<r<=base["r"] and r%2==1 and 0<alpha<Q(1,2)
    W = [sum(w[:j]) for j in range(1,7)]
    peak = T[-1]*max(W)
    chord = down(lower_log(1+eta*peak)/peak)
    def success(z):
        return chord*min(split([Q(0)]+[v-fee for v in W],z)[1])
    assert Q(base["const"])==0 and base["parts"]==24
    spec = dict(r=r,alpha=alpha,M=list(map(Q,base["M"])),P=list(map(Q,base["P"])),
                c=list(map(Q,branch["c"])),T=T,J0=Q(base["J0"]),x=Q(base["x"]),
                cap=cap,step=[v+gain for v in S],loss_coeff=L,parts=24,
                const=Q(0),success=success,band=band)
    assert all(len(spec[k])==27 and min(spec[k])>0 for k in ("M","P","c"))
    tests = [from_state(i,spec) for i in range(27)]
    margin = min(alpha*x for x,_ in tests)
    assert margin>Q(".0001")
    print(tag,"cells",27**2*24,"scaled gap floor 1e-8",int(margin*10**8),
          "success depth",max(d for _,d in tests),flush=True)


def main():
    suffix = read(cert/"signed_rows.json")
    for i in (0,2,3,5):
        if i<5:
            row = suffix[i]
            base = read(trim/(row["origin"]+".base"))
            key = base["key"]
            eta,delta = Q(base["header"][6]),Q(".175")
            v = [Q(a,row["real_scale"]) for a in row["real"]]
            L = list(map(Q,base["loss_coeff"]))
        else:
            key = "p0"
            base = read(cert/"related_work/renewal/kernel.json")
            obj = read(cert/"round70_sign/p0.json")
            eta,chi,delta = map(Q,obj["params"])
            v = [Q(a,obj["scale"]) for a in obj["b"]]
            L = list(map(Q,base["loss"]))
        S,T = [list(map(Q,base[k])) for k in ("step","T")]
        w,fee = v[:6],v[7]+2*v[6]
        reconstruct(key,w,fee,eta,T,delta,S,L)
        header = base["header"] if i<5 else (cert/"round69_pricing/nova.txt").read_text().splitlines()[1].split()
        assert (eta,T[-1])==(Q(header[6]),Q(header[10]))
        cap,band = bands(base,header)
        if i<5:
            rows = [obj for obj in suffix if obj["origin"]==row["origin"]]
            assert all((obj["real"],obj["real_scale"])==(row["real"],row["real_scale"]) for obj in rows)
        else:
            rows = [read((cert/"round71_pricing" if k in (12,16) else trim.parent/"boost")/
                         f"shrink_{k}.json") for k in range(12,25)]
            assert [o["k"] for o in rows]==list(range(12,25))
        for obj in rows:
            k = obj["k"]
            new,gain = calibrated(obj,w,fee,eta,T,cap)
            check_typeset(6,k,new,gain)
            assert max(split(S,Q(".19"))[0])+gain<3
            print("arity",k,"fee x1e11",int(new*10**11),"credit x1e14",int(gain*10**14),flush=True)
            if i<5:
                tag = obj["origin"]+(f"_{k}" if k in (8,11) else "")
                suffix_check(tag,base,w,fee,eta,T,S,L,gain,cap,band)
    print("PASS: four exact sign profiles, 18 calibrated rows, five 27-state sweeps")


if __name__=="__main__":
    main()
