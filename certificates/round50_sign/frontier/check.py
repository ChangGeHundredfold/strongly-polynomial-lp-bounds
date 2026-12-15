"""Refined quantile tails and offset-dependent exits. Based on ../rows/rowcheck.py.
Rational checks of new LP list rows, conditional on HM v2.
Adapted from related_work/advance31/check.py and HM certificates/signed_lp
and signed_fp. Not an LP solver. Changes: support both q=5 and q=6 in
the exact q-1 moment, compute its rounded cap from the row itself, and
admit chi<18 subject to the original product and price conditions.

MIT License

Copyright (c) 2026 Mohammad Hajiaghayi and Danny Mittal

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""
from fractions import Fraction as Q
from math import comb
from pathlib import Path

def log_bounds(y):
    # For 1 <= y <= 2 use 20 terms of 2 atanh((y-1)/(y+1)).
    assert y >= 1
    def series(x):
        assert 1 <= x <= 2
        t = (x-1)/(x+1)
        lo = sum(2*t**j/j for j in range(1,41,2))
        return lo, lo + 2*t**41/(1-t*t)
    m = 0
    y = Q(y)
    while y > 2:
        y /= 2
        m += 1
    a,b = series(Q(2))
    u,v = series(y)
    return m*a+u, m*b+v

def binom(q,z):
    return [comb(q,j)*z**j*(1-z)**(q-j) for j in range(q+1)]

def int_probs(a,z):
    # Integral from zero to z of each of the a+1 point probabilities.
    p = binom(a+1,z)
    return [sum(p[j+1:])/(a+1) for j in range(a+1)]

def envelope(pairs,r):
    # Minimize v + r sum mass (height-v)_+ at a breakpoint.
    assert all(height >= 0 and mass >= 0 for height,mass in pairs)
    rem = Q(1)
    v = Q(0)
    for h,mass in sorted(pairs,reverse=True):
        rem -= r*mass
        if rem <= 0:
            v = h
            break
    return v+r*sum(mass*max(0,h-v) for h,mass in pairs)

def slope(B,d,r):
    return (log_bounds(B)[0]/2-log_bounds(1+(B-1)*d)[1])/log_bounds(r)[1]

def halves(a):
    # Subdivide a Bernstein polynomial into its left and right halves.
    left, right = [], []
    while a:
        left.append(a[0])
        right.append(a[-1])
        a = [(x+y)/2 for x,y in zip(a,a[1:])]
    return left, right[::-1]

def partition(a, depth):
    if depth == 0:
        yield a
    else:
        for part in halves(a):
            yield from partition(part, depth-1)

def restrict(a):
    """Restrict a Bernstein polynomial to [0,H] by de Casteljau."""
    return [sum(v*p for v,p in zip(a[:j+1],binom(j,H))) for j in range(len(a))]

def elevate(a):
    n = len(a)-1
    return [sum(a[k]*comb(n,k)*comb(5-n,j-k)
                for k in range(max(0,j-(5-n)),min(j,n)+1))/comb(5,j)
            for j in range(6)]

def quad(eta,theta,S):
    # Outward rational bound on (-log(1-a)-a)/(theta*S^2).
    a = eta*theta*S
    assert 0 < a < 1
    val = sum(a**k/k for k in range(2,33))+a**33/(33*(1-a))
    return Q(-((-val*10**14)//(theta*S*S)),10**14)

def mix(v, a):
    return [(1-a)*x + a*y for x,y in zip(v,v[1:])]

def split(v,a):
    # Bernstein coefficients on [0,a] and [a,1].
    l,r=[],[]
    while v:
        l.append(v[0])
        r.insert(0,v[-1])
        v=mix(v,a)
    return l,r

def diff(v):
    return [y-x for x,y in zip(v,v[1:])]

def nonneg(v,depth=12):
    if min(v)>=0:
        return True
    if min(v[0],v[-1])<0 or not depth:
        return False
    return all(nonneg(a,depth-1) for a in split(v,Q(1,2)))

def evalb(v,z):
    return sum(a*b for a,b in zip(v,binom(len(v)-1,z)))

def down(a):
    return Q((10**19*a)//1,10**19)
def up(a):
    return -down(-a)

def rank_test(w,aux,k,fee):
    # Degree elevation to the k-draw density.
    q=len(w)
    d=q-1
    a=[q*v for v in w]
    n=k-1
    b=[sum(a[j]*comb(d,j)*comb(n-d,i-j) for j in range(max(i+d-n,0),min(i,d)+1))/comb(n,i) for i in range(n+1)]
    b[0]-=k*aux
    depth=13 if k==10 else 12
    total=Q(0)
    worst=Q(0)
    for j,seg in enumerate(partition(b,depth),1):
        total+=max(map(abs,seg))/2**depth
        worst=max(worst,total/(1-(1-Q(j,2**depth))**q))
    print('fee required and used', float(worst),float(fee))
    assert worst<fee
    # integral |P| <= aux+fee by triangle, or take the sharper test.
    excess=2*sum(sum(max(0,-t) for t in part) for part in partition(a,8))/(q*2**8)
    print('twice the negative mass',float(excess))
    assert excess<(Q(".020") if k>=11 else Q(".004"))
def profile(w,eta,chi,S,fee,DELTA,large):
    q=len(w)
    tau = [-y/x for x,y in zip(w,w[1:])]+[Q(0)]
    assert all(x >= y for x,y in zip(tau,tau[1:]))
    V = sum(v*v for v in w)+2*fee*(Q("1.020") if large else Q("1.004"))+fee**2
    C,high = [quad(eta,theta,S) for theta in (Q(1),chi)]
    assert 0 < C < high
    W = [sum(w[:j],Q(0)) for j in range(q+1)]
    P = [eta*(2*v-1-fee)-C*(2*v-1-fee)**2 for v in W]
    dd = [u-2*v+x for u,v,x in zip(P,P[1:],P[2:])]
    assert nonneg([-v for v in restrict(dd)]) and nonneg(restrict(diff(P))) and max(P)<3
    # Kernel after u=z+(1-z)t. Degree q in z, elevated to 5 in t.
    rows = []
    for ell in range(q):
        row = [(q-ell)*w[j]*(eta+2*fee*C-2*C*(2*W[ell]-1+w[j]))
               for j in range(ell,q)]
        rows.append(elevate(row))
    rows.append([Q(0)]*6)
    bounds = []
    for coeff in zip(*(restrict(col) for col in zip(*rows))):
        # Convexity gives an upper bound on the negative integral in each cell.
        depth = 8
        upper = sum(sum(max(-a,Q(0)) for a in seg)
                    for seg in partition(list(coeff),depth))/(6*2**depth)
        bounds.append(2*upper/eta)
    print("C_1, C_chi",C,high)
    print("upper bounds 2*integral/eta", [round(float(x),9) for x in bounds])
    assert max(bounds) < DELTA
    print("max restricted second difference",float(max(restrict(dd))))
    return P,V

H=Q('.19')
def partial_bound(w,fee):
    # Exactly q-1 marked points. Condition on the position of the outsider.
    def absolute(v):
        if not v: return Q(0)
        # rank density d sum_i v_i b_{i,d-1}; d cancels after integration
        return sum(sum(map(abs,a)) for a in partition(v,7))/128
    D=[]
    for j in range(len(w)):
        x=absolute(w[:j])
        y=absolute(w[j+1:])
        a=abs(w[j])
        D.append(sum(z*z for z in w)+2*x*y+2*(a+fee)*(x+y)+2*a*fee+fee**2)
    return max(max(row) for row in partition(D,7))

def refine(q,u,H,b,weights,M,f,cases,pieces=6):
    # Coupled binomial upper quantile, clipped to the mass of each count.
    assert 0<=u<H<1/b<1
    lo,hi=int_probs(q,u),int_probs(q,H)
    mass=[y-x for x,y in zip(lo,hi)]
    old=[Q(0)]*(q+1)
    ceiling=[M/(weights[l]*b**(q-l)) for l in range(q+1)]
    prev=Q(0)
    for t in range(1,pieces+1):
        end=H*t/pieces
        s=max(u,end)
        base=int_probs(q,s)
        tail=binom(q,end)
        y=[a-x+(H-s)*z for a,x,z in zip(base,lo,tail)]
        for l in range(q+1):
            cum=min(mass[l],sum(y[l:]))
            ht=M*((1/b-prev)/(1-prev))**(q-l)/weights[l]
            ht=max([ht]+ceiling[:l])
            add=cum-old[l]
            assert 0<=add and 0<ht<=max(ceiling[:l+1])
            if add:
                cases[4].append((up(ht),up(f*add)))
                cases[5].append((up(f*ht),up(add)))
            old[l]=cum
        prev=end
    assert old==mass


def verify(k,name="row",*,partition=True,variable_exit=True):
    k0=k
    a0,a1=(Q(4),Q(3)) if k>=11 else {10:(Q(3),Q(3)),9:(Q("2.5"),Q(3)),8:(Q(2),Q("2.5")),7:(Q("1.75"),Q("2.25"))}[k]
    if not variable_exit:
        a0=a1=Q(1)
    data=Path(__file__).parent/(name+str(k)+'.txt')
    lines=iter(data.read_text().splitlines())
    aux,fee,DELTA,rate,hat,*w=map(Q,next(lines).split())
    q,N,r,B,d,rho,eta,U,alpha,t1,chi=map(Q,next(lines).split())
    assert q==(5 if k==7 else 6) and N.denominator==1 and N>=1 and r.denominator==1 and r>1 and r%2
    q,N,r=int(q),int(N),int(r)
    assert 7<=k<=14 and len(w)==q and all(w) and sum(w)==1
    assert 0<fee<1 and 0<aux<2 and 0<DELTA<1
    rank_test(w,aux,k,fee)
    ids=range(N)
    g,M,c,*F=[list(map(Q,next(lines).split())) for _ in range(N+3)]
    assert len(F)==N and all(len(v)==N for v in [g,M,c]+F)
    assert 0<d<1<B and 0<rho<1 and U>0 and 0<alpha<Q(1,2)
    assert all(a>0 for a in M+c) and g[0]==1 and min(diff(g))>0
    assert all(0<t<=1 for a in F for t in a) and 1<=t1<=chi and 1<chi<18
    Z=1+(B-1)*d
    beta=B/Z
    x=rho/beta
    sh=log_bounds(beta**(q+1)/rho)[0]/log_bounds(r)[1]
    print('rate,slope (down)',float(slope(B,d,r)),float(sh),'used',float(rate),float(hat))
    assert slope(B,d,r)>rate>0 and sh>hat>0
    T=[Q(1)]*(q-1)+[t1,chi]
    W=[sum(w[:j],Q(0)) for j in range(q+1)]
    assert W[-1]==1 and min(W[1:])>fee
    S=sum(map(abs,w))+fee
    assert 0<eta<1 and eta*chi*S<1 and S<(8 if k>=11 else 4)
    # Temporary winner markets. Count k comparisons to ground and k(k-1)/2 between draws.
    penalty=2*S+k*(k+1)*aux
    pen=-(-penalty//1)
    assert pen >= penalty and pen<=(300 if k>=11 else 120)
    xi=Q(1,10**15)
    labels=2*10**15-1
    quant=10**31
    eps_s=Q(1,10**8)
    assert 21*(xi+Q(labels,quant))<=eps_s/(8*chi*(S+pen))
    assert 0<eps_s/(48*chi*aux)<=Q(1,2)
    print('ambiguity penalty',pen)
    C=[quad(eta,t,S) for t in T]
    assert min(diff(C))>=0
    step,V=profile(w,eta,chi,S,fee,DELTA,k>=11)
    assert (Z*g[-1]-1)/(B-1)<=Q('.19')
    chord=down(log_bounds(1+eta*chi*max(W))[0]/(chi*max(W)))
    def success(u):
        # A uniform bound on all activation lengths in [u,1].
        poly=[Q(0)]+[t-fee for t in W[1:]]
        return chord*min(split(poly,u)[1])
    Vpartial=up(partial_bound(w,fee))
    print("exact q-1 moment cap",float(Vpartial))
    assert Vpartial<S*S
    cap=[(B-beta*g[j]/g[-1])/(B-1) for j in ids]
    assert all(0<p<1 for p in cap)
    def loss(p):
        assert 0<=p<1
        res=eta*DELTA
        for j in (q-1,q):
            coeff=[Q(z>=j)*Vpartial for z in range(q)]+[V]
            assert nonneg(split(diff(coeff),p)[0])
            res+=(C[j]-C[j-1])*evalb(coeff,p)
        return res
    def band(i,j):
        H=(Z*g[i]/g[j]-1)/(B-1)
        u=(Z*g[i]/g[j+1]-1)/(B-1) if j+1<N else Q(0)
        b=beta*g[j]/g[i]
        assert 0<=u<H<1 and b>1 and b*(1+(B-1)*H)==B
        return u,H,b,F[i][j]*U/g[i],(1/b-u)/(1-u)
    def marked(i,j,k):
        return M[j]/(T[k]*band(i,j)[2]**(q-k))
    m=[[max(marked(i,j,k) for k in range(q+1)) for j in ids] for i in ids]
    O=[max(a) for a in m]
    D=[max(m[i][j]*F[i][j] for j in ids) for i in ids]
    o,op=max(O),max(D)
    J=up(log_bounds(r)[1])
    assert 1<=min(a0,a1)<=max(a0,a1)<r
    s0=Q(1,r-1)
    floor0,floor1=a0/(r-a0),a1/(r-a1)
    J0,J1=[up(log_bounds(r/a)[1]) for a in (a0,a1)]
    eps=Q(1,10**8)
    delta=Q(2,1000)
    P=[]
    L=[]
    entry_slacks=[]
    floor_slacks=[]
    for i in ids:
        cases=[[] for _ in range(8)]
        left=Q(1)
        piecewise={3:Q(0),6:Q(0)}
        for j in ids:
            u,H,b,f,t=band(i,j)
            assert 0<t<1
            if partition:
                refine(q,u,H,b,T,M[j],f,cases)
            # Only E3 and E6 have no state-dependent factor or present birth.
            length=min(H-u,left/f)
            left-=length*f
            for a,index in [(q+1,3),(q,6)]:
                x1=H-length
                if not length:
                    continue
                start=int_probs(a,x1)
                for i1 in range(1,9):
                    x2=H-length*(8-i1)/8
                    end=int_probs(a,x2)
                    t0=(1/b-x1)/(1-x1)
                    part=[]
                    for count,(lo,hi) in enumerate(zip(start,end)):
                        val=up(t0**(a-count))
                        part.append((val,up((hi-lo)/(x2-x1))))
                    piecewise[index]+=up((x2-x1)*f*envelope(part,r))
                    x1,start=x2,end
            for a in (q,q+1):
                for k,(lo,hi) in enumerate(zip(int_probs(a,u),int_probs(a,H))):
                    y=hi-lo
                    z=t**(a-k)
                    if a==q:
                        cases[0].append((z*O[j],y*f))
                        cases[1].append((z*f*O[j],y))
                        cases[7].append((z*f,y))
                        if partition: continue
                        local=max(marked(i,j,l) for l in range(k+1))
                        cases[4].append((local,y*f))
                        cases[5].append((local*f,y))
                    else:
                        cases[2].append((z*D[j],y*f))
        E=[piecewise[idx] if idx in piecewise else envelope(p,r) for idx,p in enumerate(cases)]
        assert left==0
        tail=o*x/(1-x)
        R=(x*(E[4]+E[5])+x**2*(E[0]+E[1]+tail*(E[6]+E[7]))
           +x*U*rho/g[i]*(E[2]+E[3]*(tail+rho/(1-rho)*(op+tail))))
        nominal=tail*(1+U/g[i]/(1-rho))
        R1=x*(E[4]+E[5])
        R2=x*x*(E[0]+E[1])+x*U*rho/g[i]*E[2]
        R3=R-R1-R2
        assert R3==x**2*tail*(E[6]+E[7])+x*U*rho/g[i]*E[3]*(tail+rho/(1-rho)*(op+tail))
        assert min(R1,R2,R3)>=0
        expense=M[i]*(J0+r*eta*eps)+R1*(J1+r*floor0)+R2*(J+r*floor1)+R3*(J+r*s0)
        P.append(up(expense+delta))
        assert c[i]/2-P[i]>2*(M[i]+nominal)*max(floor0,floor1,s0)+delta,(k0,i,float(c[i]/2-P[i]),float(2*(M[i]+nominal)*max(floor0,floor1,s0)+delta))
        peak=c[i]+r*M[i]*(loss(cap[i])-loss(Q(0)))
        entry_slacks.append(c[i]/2-P[i]-2*(M[i]+nominal)*max(floor0,floor1,s0))
        floor_slacks.append(delta-peak*(1-2*alpha)/(2*1000000001))
        assert peak*(1-2*alpha)/(2*1000000001)<delta-Q(1,10000)
        L.append(M[i]*(evalb(step,band(i,0)[1])-loss(cap[i])))
    gaps=[]
    cuts=[]
    for i in ids:
        cells=[]
        for j in ids:
            u,H,b,f,t=band(i,j)
            m=f*(H-u)
            lam=x/b**q
            a=M[i]*(evalb(step,H)-evalb(step,u))
            assert 0<=b*H<=cap[j]
            cc=c[j]+r*M[j]*(loss(cap[j])-loss(b*H))
            assert cc>=c[j]
            y=lam*((1-alpha)*cc-P[j])
            l=lam*(1-2*alpha)*cc
            assert a>0 and y>0 and l>0
            cells.append((u,m,a,y,l))
        shortfall=max(l-y for u,m,a,y,l in cells)
        if shortfall>0:
            bad=max(y for u,m,a,y,l in cells if l>y)
            # A cutoff may lie inside a band. No change to the H3 integration.
            lo,hi=Q(0),band(i,0)[1]
            assert M[i]*success(hi)>=shortfall
            for _ in range(12):
                mid=(lo+hi)/2
                if M[i]*success(mid)>=shortfall: hi=mid
                else: lo=mid
            assert M[i]*success(hi)>=shortfall
            cover=Q(0)
            for j,(u,m,a,y,l) in enumerate(cells):
                if y>bad:
                    _,end,_,density,_=band(i,j)
                    cover+=density*max(0,end-max(u,hi))
            cuts.append(cover)
            assert cover>1,(i,float(cover),float(shortfall/M[i]/eta))
        for theta in [Q(0)]+[cell[3] for cell in cells]:
            total=L[i]+theta
            for u,m,a,y,l in cells:
                total-=max(0,a-min(m,a/l)*max(0,y-theta))
            gap=r*total-c[i]
            assert gap>0,(q,i,theta,float(gap))
            gaps.append(gap)
    print('cutoff min capacity',float(min(cuts)) if cuts else 'not needed')
    print('dual tests',len(gaps),'minimum gap',float(min(gaps)))
    reserves=[alpha*min(gaps), min(floor_slacks), min(entry_slacks)]
    print('alpha gap, floor slack, entry slack',*(float(t) for t in reserves))
    assert min(reserves)>Q(1,10000)
    assert len(gaps)==N*(N+1)
    return rate,hat


if __name__=="__main__":
    import sys
    if not __debug__: raise RuntimeError("Enable assertions")
    name=sys.argv[1] if len(sys.argv)>1 else "row"
    for k in list(map(int,sys.argv[2:])) or [12,11,10,9,8,7]:
        print("K",k,flush=True)
        print(verify(k,name),flush=True)
