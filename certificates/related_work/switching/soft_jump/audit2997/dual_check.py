"""Independent H3 minimum: nonnegative truncated ramps, rounded down.
H4 uses dyadic interval subdivision, independent of the original cutoff.
The input consists of the underlying row data passed to tester.test().
"""
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("assertions required")


def bernstein(coef, p):
    n = len(coef)-1
    return sum(comb(n,j) * p**j * (1-p)**(n-j)*x for j,x in enumerate(coef))


def from_state(i, spec):
    r=spec["r"]
    alpha=spec["alpha"]
    weights, losses = spec["T"], spec["loss_coeff"]
    M, c, caps = spec["M"], spec["c"], spec["cap"]
    P, J = spec["P"], spec["J0"]
    n = spec["parts"]
    q = len(weights)-1
    # Use an explicit minimum over prefix constraints, not a recurrence.
    rebate=[min(J*(1-1/Q(weights[a]))+r*alpha*(losses[t]-losses[a])
                for a in range(t+1)) for t in range(q+1)]
    assert all(x<=y for x,y in zip(losses,losses[1:]))
    base=lambda t: bernstein(spec["step"],t)
    loss=lambda t: bernstein(losses,t)
    peak=c[i]+r*M[i]*(loss(caps[i])-loss(Q(0)))
    assert Q(2,1000)-peak*(1-2*alpha)/(2*1000000001)>Q(1,10000)
    cells=[]
    scale=10**26
    lower=lambda v: (scale*v)//1
    pieces=[]
    # At v large, all ramps vanish and the original band gains telescope.
    const=M[i]*(base(Q(0))-loss(caps[i])-spec["const"])
    top=spec["band"](i,0)[1]
    last=top
    for j in range(len(M)):
        u,H,b,f=map(Q,spec["band"](i,j)[:4])
        assert H==last
        last=u
        a=M[i]*(base(H)-base(u))/n
        width=(H-u)/n
        z=loss(caps[j])
        transfer=spec["x"]/b**q
        for t in range(1,n+1):
            hi=u+width*t
            p=hi*b
            gain=c[j]+r*M[j]*(z-loss(p))
            y=transfer*((1-alpha)*gain-P[j]+M[j]*bernstein(rebate,p))
            slope=transfer*(1-2*alpha)*gain
            assert min(a,width,f,y,slope)>0
            cells.append((hi-width,hi,f,y,slope-y))
            pieces.append((lower(a)*scale,lower(min(f*width,a/slope)),lower(y)))
    assert last==0 and all(min(item)>0 for item in pieces)
    # Between successive y's the objective is concave. Test both endpoints,
    # even when two ramps coincide. The final ray has slope one.
    best=None
    for v in {0}|{t[2] for t in pieces}:
        total=(lower(const)+v)*scale
        for ceiling,m,y in pieces:
            if y>v:
                ramp=m*(y-v)
                total+=min(ceiling,ramp)
        best=total if best is None else min(total,best)
    gap=r*Q(best,scale**2)-c[i]
    assert alpha*gap>Q(1,10000), (i,gap)
    need=max(s for _,_,_,_,s in cells)
    levels=0
    if need>0:
        bad=max(y for _,_,_,y,s in cells if s>0)
        good=[(a,h,f) for a,h,f,y,_ in cells if y>bad]
        assert M[i]*spec['success'](top)>=need
        stack=[(Q(0),Q(top),0)]
        while stack:
            a,h,depth=stack.pop()
            levels=max(levels,depth)
            success=M[i]*spec["success"](a) if a else Q(0)
            if success>=need:
                continue
            credit=sum(f*(b-max(l,h)) for l,b,f in good if b>h)
            if success >= need*max(0,1-credit):
                continue
            assert depth<32, (i,a,h)
            v=(a+h)/2
            stack.extend([(a,v,depth+1),(v,h,depth+1)])
    return gap,levels
