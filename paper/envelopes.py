"""Upper envelopes for all support budgets of an execution component.

The evidence is integral. Float conversions, if any, are confined to callers.
See Appendix I for the transfer and rounding rules.
"""
from fractions import Fraction as Q
from math import comb
from bisect import bisect_right
from itertools import accumulate
if not __debug__:
    raise RuntimeError("Enable assertions")
D=100
S=1<<D
def up(x): return -((-x*S)//1)
def div(x): return (x+S-1)>>D

def grids(r,ratio):
    assert 1<ratio<2
    v=[S]
    while v[-1]>S//10**12:
        v.append(int(v[-1]/ratio))
    V=[0]+list(reversed(v))
    W=V[:]
    while W[-1]<r*S:
        W.append(min(r*S,int(W[-1]*ratio)+1))
    return V,W

def hull(V,W,y):
    """Support lines, indexed by the smaller abscissa of each V interval."""
    n=len(V)
    assert y[0]==0 and len(W)==len(y)
    h=[]
    for i,a in enumerate(y):
        if i and a<y[i-1]:a=y[i]=y[i-1]
        while len(h)>=2:
            j,k=h[-2:]
            if (a-y[k])*(W[k]-W[j])<(y[k]-y[j])*(W[i]-W[k]):break
            h.pop()
        h.append(i)
    sl=[];intercept=[]
    for i,j in zip(h,h[1:]):
        length=W[j]-W[i]
        a=-(-((y[j]-y[i])<<D)//length)
        b=-(-(W[j]*y[i]-W[i]*y[j])//length)
        assert min(a,b)>=0
        sl.extend([a]*(j-i))
        intercept.extend([b]*(j-i))
        if j>=n-1:break
    return sl,intercept

def fill(V,W,edges):
    """Edges have a shared event of t/r. Capacities are paid at most once."""
    caps=[c for c,_ in edges]
    result=[]
    for vals in zip(*(w for _,w in edges)):
        rem=S; cost=0
        for h,c in sorted(zip(vals,caps),reverse=True):
            if c>=rem:
                cost+=rem*h
                break
            cost+=h*c
            rem-=c
        result.append(div(cost))
    return hull(V,W,result)

def convolve(V,edges):
    """Pivot budgets can vary. Free each increasing slope segment separately."""
    econ=[]
    for mass,v in edges:
        # mass already includes the probe count
        y=list(accumulate(v,max))
        assert len(y)==len(V) and y[0]==0 and mass>0
        for i in range(1,len(V)):
            dx=V[i]-V[i-1]
            dy=y[i]-y[i-1]
            if dy:
                econ.append((-(-(dy<<D)//dx),div(mass*dx)))
    # Do not interpolate sampled values of this concave function. A breakpoint
    # can be strictly inside a grid interval. Use whole supporting lines.
    slopes=[]
    offsets=[]
    start=0
    val=0
    for slope,width in sorted(econ,reverse=True):
        while len(slopes)+1<len(V) and V[len(slopes)+1]<=start+width:
            slopes.append(slope)
            offsets.append(div(val-start*slope))
        if len(slopes)+1==len(V):break
        start+=width
        val+=slope*width
    slopes.extend([0]*(len(V)-1-len(slopes)))
    offsets.extend([div(val)]*(len(V)-1-len(offsets)))
    return slopes,offsets

def branch(V,grid,r,a,b,h,k):
    """Compile nonnegative endpoint coefficients of one transport envelope."""
    assert 0<h<1/b<1
    low=(1/b-h)/(1-h)
    weight=up(k*r/b**a)
    # For every interval select a supporting affine piece of the top-mass
    # function of X. Piece choice affects quality only, never soundness.
    result=[]
    i=2
    p=Q(0)
    cost=Q(0)
    for t in range(a,-1,-1):
        hi=p+comb(a,t)*h**t*(1-h)**(a-t)*r
        height=low**(a-t)
        c=cost-p*height
        # The composed line is r*k/b**a * (intercept+slope*b**a*H(t/r)).
        m=k*height
        z=k*c
        stop=up(hi)*2
        if i==len(grid) or grid[i]+grid[i-1]>stop:
            cost+=(hi-p)*height
            p=hi
            continue
        am=m.numerator*z.denominator
        az=z.numerator*m.denominator*S
        den=m.denominator*z.denominator
        mul=b**a/(k*r)
        num=mul.numerator
        bot=2*den*mul.denominator
        while i<len(grid) and grid[i]+grid[i-1]<=stop:
            L=grid[i-1];R=grid[i]
            l=am*L+az
            y=am*R+az
            j=max(0,min(len(V)-2,bisect_right(V,((l+y)*num)//bot)-1))
            left=-(-l//den)
            right=-(-y//den)
            result.append((j,left,right))
            i+=1
        cost+=(hi-p)*height
        p=hi
    assert i==len(grid)
    return weight,result

def transfer(tab,grid,child):
    weight,cells=tab
    slopes,offsets=child
    # The first interval is controlled directly by density <= 1.
    ans=[0]
    old=grid[1]*S
    for j,L,R in cells:
        s=slopes[j]
        c=offsets[j]*weight
        lo=c+L*s
        ans.append(max(old,lo))
        old=c+R*s
    ans.append(old)
    return ans

def controls(q,u,h,b):
    """Bernstein controls for probabilities and probability*height."""
    for m in range(q+1):
        def terms(z):
            P=[Q(1)]
            for t in [u]*(q-m)+[h]*m:
                P=[a*(z-t)+b*t for a,b in zip(P+[Q(0)],[Q(0)]+P)]
            return P
        yield list(map(lambda x:int(x*S),terms(Q(1)))),terms(1/b)

def strict_profile(q,r,N,band,F,M,T,o,op,V,i,divs):
    # v thresholds represent values of normalized heights, not set sizes.
    levels=sorted({int(S*Q(z)) for z in """0 .00001 .00003 .00006 .0001 .0002 .0003 .0005 .0008 .0015 .002 .003 .004 .006 .0075 .009 .012 .015 .020 .025 .030 .034 .0375 .039 .042 .045 .05 .06 .07 .08 .1 .13 .16 .18 .20 .21 .22 .23 .24 .25 .26 .27 .28 .29 .30 .35 .4 .5 .65 .8 1""".split()} | {int(S*Q(97,100)**n) for n in range(140)})
    K=len(levels)
    a0=[0]*K
    p0=[0]*K
    for j in range(N):
        u,H,b,f,_=band(i,j)
        A=[0]*K;P=[0]*K
        widths=[up(r*(H-u)*c/(divs*(q+1))) for c in [f,Q(1)]]
        xi=M[j]/o
        xp=F[i][j]*M[j]/op
        def update(yy,c,st):
            values=[up(c*t/d)*S for t,d in zip(X,T)]
            for k,z in enumerate(levels):
                mx=sum(x for a,w in zip(values,p) if (x:=a-w*z)>0)
                if mx>yy[k]:yy[k]=mx
                if mul:st[k]+=mul*yy[k]
        knots=[Q(0)]
        if u:knots.extend([u*t/divs for t in range(1,divs+1)])
        knots.extend([u+(H-u)*t/divs for t in range(1,divs+1)])
        for L,R in zip(knots,knots[1:]):
            for p,X in controls(q,L,R,b):
                mul=widths[0] if L>=u else 0
                update(A,xi,a0)
                mul=widths[1] if L>=u else 0
                update(P,xp,p0)
    def to_table(Y):
        lines=[(v,-(-y>>(2*D))) for v,y in zip(levels,Y)]
        lines.append((S,0))
        pairs=[min(lines,key=lambda pair:(pair[0]*x+pair[1]*S)) for x in V[1:]]
        return tuple(zip(*pairs))
    return to_table(a0),to_table(p0)

def intersect(A,B,V):
    """All lines are global supports. A and B bound the same actual profile."""
    out=[]
    for (sa,ca),(sb,cb) in zip(A,B):
        lines=sorted(set(zip(sa,ca)) | set(zip(sb,cb)) | {(S,0)},reverse=True)
        hull=[]
        for m,z in lines:
            if hull and m==hull[-1][0]:hull.pop()
            while len(hull)>=2:
                a,b=hull[-2]
                c,d=hull[-1]
                if (d-b)*(c-m)<(z-d)*(a-c):break
                hull.pop()
            hull.append((m,z))
        p=0
        pairs=[]
        for j in range(1,len(V)):
            x=2*S if j==len(V)-1 else V[j-1]+V[j]
            while p+1<len(hull):
                a,b=hull[p]
                c,d=hull[p+1]
                if (a-c)*x<2*(d-b)*S:break
                p+=1
            pairs.append(hull[p])
        out.append(tuple(zip(*pairs)))
    return out

def barrier(q,r,N,band,parts,num,ratio):
    V,W=grids(r,ratio)
    ids=range(N)
    jobs=[]
    for i in ids:
        cols=[]
        for j in ids:
            u,H,b,f,_=band(i,j)
            for p in range(1,parts+1):
                h=u+(H-u)*p/parts
                cap=up(f*(H-u)/parts)
                cols.append((j,cap,branch(V,W,r,q+1,b,h,Q(1))))
        jobs.append(cols)
    high=[([S]*len(V),[0]*len(V)) for _ in ids]
    out=[]
    for step in range(num):
        curr=[fill(V,W,[(m,[div(y) for y in transfer(z,W,high[j])]) for j,m,z in cols])
              for cols in jobs]
        high=intersect(curr,high,V)
        out.append(high)
    return out

def bound(q,r,N,band,F,M,T,o,op,x,rho,g,U0,depth=8,parts=3,*,ratio=Q(6,5),
          mesh=2,horizon=None,recap=3,initial=None,trace=None,extra=5):
    assert type(parts) is int and parts>=1 and type(depth) is int and depth>=1
    assert mesh>=1 and 0<x<1 and 0<rho<1 and 0<op<=o
    assert type(recap) is int and 1<=recap<=3
    if horizon is None:horizon=depth
    assert horizon>=depth and type(horizon) is int
    V,W=grids(r,ratio)
    if initial is not None:
        assert isinstance(initial,Q) and Q(1,10**22)<=initial<=Q(1,100)
        while V[1]>initial*S:
            t=int(V[1]/ratio)
            V.insert(1,t)
            W.insert(1,t)
    ids=range(N)
    I=[];P=[]
    jobs=[[],[],[]]
    for i in ids:
        cols=[[],[],[]]
        for j in ids:
            u,H,b,f,_=band(i,j)
            assert 0<=u<H<1/b and f>0 and 0<F[i][j]<=1
            for p in range(1,parts+1):
                h=u+(H-u)*p/parts
                cap=up(f*(H-u)/parts)
                mass=up(r*(H-u)/parts)
                cols[0].append((j,cap,branch(V,W,r,q,b,h,Q(1))))
                cols[1].append((j,mass,branch(V,V,1,q,b,h,F[i][j])))
                cols[2].append((j,cap,branch(V,W,r,q+1,b,h,Q(1))))
        for job,col in zip(jobs,cols):job.append(col)
        a,c=strict_profile(q,r,N,band,F,M,T,o,op,V,i,mesh)
        I.append(a);P.append(c)
    def push(Y,idx):
        if idx==1:
            return [convolve(V,[(m,[div(y) for y in transfer(z,V,Y[j])]) for j,m,z in cols])
                    for cols in jobs[idx]]
        return [fill(V,W,[(m,[div(y) for y in transfer(z,W,Y[j])]) for j,m,z in cols])
                for cols in jobs[idx]]
    def profile(Y):
        return [Q(min(S,s[len(V)-2]+c[len(V)-2]),S) for s,c in Y]
    high=[([S]*len(V),[0]*len(V)) for _ in ids]
    last=high
    upper=[]
    bars=barrier(q,r,N,band,2*parts,min(extra,horizon),Q(21,20)) if extra else []
    for step in range(horizon):
        fresh=bars[step] if step<len(bars) else push(last,2)
        last=intersect(fresh,last,V)
        upper.append(last)
    # Row l=3 represents m=3,4,... with normalized weights (1-x)x**(m-3).
    # Row d=horizon+1 represents all d>horizon with weights (1-rho)rho**(d-horizon-1).
    # Index K is the tail (offset K+1 and higher), the previous K buckets are individual.
    K=48
    details=[[Q(0)]*N for _ in range(K+1)]
    from functools import lru_cache
    @lru_cache(None)
    def pieces(l,d):
        ans=[Q(0)]*K
        for a in range(l,K if l==3 else l+1):
            v=(1-x)*x**(a-3) if l==3 else Q(1)
            if d==horizon+1:
                for b in range(d,K-a):ans[a+b]+=v*(1-rho)*rho**(b-d)
            elif a+d<K: ans[a+d]+=v
        ans.append(1-sum(ans))
        assert min(ans)>=0 and sum(ans)==1
        return [(j,u) for j,u in enumerate(ans) if u]
    def put(i,l,d,t):
        for j,u in pieces(l,d):details[j][i]+=t*u
    for l in range(4):
        if l:I,P=push(I,0),push(I,1)
        scale=x**(l+1)/(1 if l<3 else 1-x)
        factor=op if not l else o
        for i,v in enumerate(profile(I)):
            put(i,l,0,scale*o*v)
        for d in range(horizon+1):
            if d:P=intersect(push(P,2),upper[d-1],V)
            U=profile(upper[d-1]) if d else [Q(1)]*N
            for i,v in enumerate(profile(P)):
                if trace is not None:trace(l,d,i,v,U[i])
                put(i,l,d,scale*factor*U0/g[i]*rho**d*v)
        for i,v in enumerate(profile(upper[-1])):
            put(i,l,horizon+1,scale*factor*U0/g[i]*rho**(horizon+1)/(1-rho)*v)
        if l==2:
            I=high
            for _ in range(recap-1):I=push(I,0)
    return details
