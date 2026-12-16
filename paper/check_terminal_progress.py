"""Exact progress checks for S7 and S5, conditional on supplied history charges."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_progress import (Q,comb,read,profiles,from_state,quad,split,down,lower_log,check_typeset,
                            tangent,restrict,bern,diff,nonneg,lift)
from check import partition

if not __debug__:
    raise RuntimeError("Enable assertions")


def delete(x,j):
    return (x&((1<<j)-1)) | ((x>>(j+1))<<j)


def extend(table,n,q):
    out = []
    for word in range(1<<n):
        num = sum(table[delete(word,j)] for j in range(n))
        val,rem = divmod(num,n-q)
        assert rem==0
        out.append(val)
    return out


def losses(w,fee,eta,T,C):
    q = len(w)
    scale = 10**16
    x = [sum(t if i>>j&1 else -t for j,t in enumerate(w))-fee for i in range(1<<q)]
    def costs(t):
        strong = eta**2*t>=2*C*(1+eta*t*(sum(map(abs,w))+fee))**2
        def loss(v):
            ceiling = eta*v-C*v*v if strong else -lower_log(1/(1+eta*v))
            return ceiling-lower_log(1+eta*t*v)/t
        return [-((-scale*loss(v))//1) for v in x]
    small,full = map(costs,T[-2:])
    squares = [int(t*t*10**12) for t in x]
    for n in range(q+1,16):
        prev = small
        small,full,squares = [extend(a,n,q) for a in (small,full,squares)]
    partial = max(v-prev[delete(word,j)] for word,v in enumerate(small) for j in range(15))
    last = Q(max(full),scale*comb(15,q))
    if q==5:
        neg = sum(max(0,-v) for a in partition([q*y for y in w],8) for v in a)/(q*256)
        assert 2*neg<Q(".004")
        V = sum(t*t for t in w)+2*fee*Q("1.004")+fee**2
        last = min(Q(max(a-m*b for a,b in zip(full,squares)),scale*comb(15,q))
                   +Q(m,10000)*V for m in range(201))
    return [Q(0)]*(q-1)+[Q(partial,scale*comb(14,q-1)),last]


def run(tag):
    data = read(profiles/(tag+".json"))
    raw,head,g,*F = [list(map(Q,s.split())) for s in data.pop("source")]
    aux,fee,delta,_,_,*w = raw
    q,n,_,B,d,rho,eta,U,_,t,chi = head
    q = int(q)
    assert (tag,q,n,data["r"]) in [("S5",4,12,7285),("S7",5,12,14129)]
    assert len(g)==len(F)==12 and all(len(x)==12 for x in F)
    assert len(w)==q and sum(w)==1 and 0<eta*chi*(sum(map(abs,w))+fee)<1
    assert all(x*y<0 for x,y in zip(w,w[1:]))
    assert max(diff([-v/u for u,v in zip(w,w[1:])]))<=0
    T = [Q(1)]*(q-1)+[t,chi]
    assert T==list(map(Q,data["T"])) and T==sorted(T)
    C = quad(eta,Q(1),sum(map(abs,w))+fee)
    W = [sum(w[:i],Q(0)) for i in range(q+1)]
    assert 0<fee<min(W[1:])
    H = Q(".19") if q==5 else Q(".23")
    knots = [0,488,569,798,940,1000] if q==5 else [0,1000]
    raw = [2*a-1-fee for a in W]
    v = split([eta*x-C*x*x for x in raw],H)[0]
    controls = [y-tangent(w,fee,eta,C,knots,i,H,False)+eta*delta for i,y in enumerate(v)]
    S = list(map(Q,data["step"]))
    assert controls==split(S,H)[0] and Q(data["const"])==eta*delta
    assert nonneg(diff(controls)) and nonneg([-x for x in diff(diff(controls))]) and max(controls)<3
    L = losses(w,fee,eta,T,C)
    assert L==list(map(Q,data["loss_coeff"])) and sorted(L)==L
    # Fixed-arity comparison against the actual auxiliary table.
    u = [Q(a,1000) for a in [1200,-220,30,10,2,1]] if q==5 else [aux]+[Q(0)]*4
    k = len(u)
    check_typeset(q,k,fee,Q(0))
    assert min(sum(u[:j]) for j in range(1,k+1))>0 and u[-1]>=0
    slope = min(min(restrict([k*(k-1)*(x-y) for x,y in zip(u,u[1:])],i,4)) for i in range(4))
    assert slope>=0
    if q==5:
        assert slope==Q(297,12800) and k*u[-1]==Q(3,500)
    else:
        assert aux==Q("1.00238")
    err = [a-k*b for a,b in zip(lift([q*y for y in w],k),u)]
    count = 16 if q==5 else 4096
    total = peak = Q(0)
    for i in range(count):
        for j,val in enumerate(restrict(err,i,count),1):
            total += abs(val)/(count*k)
            den = 1-Q((k-j)*(count-i)**q+j*(count-i-1)**q,k*count**q)
            peak = max(peak,total/den)
    assert peak<fee
    assert peak==Q(9069410323177,314572800000000) if q==5 else peak<Q(".024287")
    beta = B/(1+(B-1)*d)
    cap = [(B-beta*y/g[-1])/(B-1) for y in g]
    assert cap==list(map(Q,data["cap"])) and Q(data["x"])==rho/beta
    assert min(diff(g))>0 and g[0]==1 and 0<min(cap)<=max(cap)<1
    def band(i,j):
        top = lambda y: (B/beta*g[i]/y-1)/(B-1)
        b = beta*g[j]/g[i]
        h = top(g[j])
        lo = top(g[j+1]) if j<11 else Q(0)
        assert 0<=lo<h<=H and b*h<=cap[j] and b>1 and 0<F[i][j]<=1
        return lo,h,b,U*F[i][j]/g[i]
    chord = down(lower_log(1+eta*chi*max(W))/(chi*max(W)))
    def success(z):
        return chord*min(split([Q(0)]+[a-fee for a in W[1:]],z)[1])
    for name in ("M","c","P"):
        data[name] = list(map(Q,data[name]))
        assert len(data[name])==12 and min(data[name])>0
    for name in ("alpha","J0","x","const"):
        data[name] = Q(data[name])
    assert 0<data["alpha"]<Q(1,2) and min(data["J0"],data["x"])>0
    data.update(T=T,step=S,loss_coeff=L,success=success,cap=cap,band=band)
    assert data["parts"]==(24 if q==5 else 96)
    gaps = [from_state(i,data) for i in range(12)]
    print(tag,"fee slack floor 1e-9",int((fee-peak)*10**9),"cells",144*data["parts"],
          "scaled gap floor 1e-8",int(min(v for v,_ in gaps)*data["alpha"]*10**8),
          "success depth",max(h for _,h in gaps),flush=True)


if __name__=="__main__":
    run("S7")
    run("S5")
