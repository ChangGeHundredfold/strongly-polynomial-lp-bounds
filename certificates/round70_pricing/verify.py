"""One-sided integer H3/H4 tests on the actual transfer cells."""
import sys
from pathlib import Path
home=Path(__file__).resolve().parent
renew=home.parent/'related_work/renewal'
sys.path.insert(0,str(renew))
from model import *
# The scalar inputs, six-way band splitting and one-sided sweep are those of
# related_work/renewal/verify.py. The following rescaling and H4 test are new.
keys0=[12,13,14,15,*range(17,26)]
profile=json.loads((home/'profile.json').read_text())
assert list(map(Q,profile['step']))==S and list(map(Q,profile['loss']))==L
assert len(profile['tab'])==49 and all(len(row)==40 and min(row)>=0 for row in profile['tab'])
R=[[Q(row[i//2],10**19) for row in profile['tab']] for i in range(79)]
def read(k):
    record=json.loads((home/f'row{k}.json').read_text())
    assert record['k']==k and k in keys0
    return record
def tilted(r,rate,table):
    assert rho==Q('.94') and rho<=rate<1 and x==rho/beta and 7<=r<=111339 and r%2
    assert len(table)==50 and table==init and len(R)==79
    t=rate/rho
    factors=[t**i for i in range(1,50)]
    factors[-1]*=(1-x)/(1-x*t)*(1-rho)/(1-rate)
    payment,ell=costs(r,table,up,log_bounds)
    tail=[up(f*p) for f,p in zip(factors,payment[1:],strict=True)]
    penalties=[up(mi*(payment[0]+r*eta*Q('1e-8'))+sum(t*v for t,v in zip(row,tail,strict=True))+Q('.002')) for mi,row in zip(M,R)]
    return payment[0],ell,penalties
from math import comb
E=10**22
def lo(t):return t*E//1
def hi(t):return -lo(-t)
def dot(u,v):return sum(a*b for a,b in zip(u,v,strict=True))
def basis(p):
    assert 0<=p<=1
    a,t=p.numerator,p.denominator
    return [comb(6,j)*a**j*(t-a)**(6-j)*E//t**6 for j in range(7)]
def ramp(pieces):
    # min_{v >= 0} v+sum min(a,m(y-v)_+) in E^2 units
    I=0;D=E;knots=[]
    for a,m,y in pieces:
        I+=min(a,m*y)
        knots.append((y,1,m))
        if m*y<=a:D-=m
        else:knots.append(((m*y-a)//m,-1,m))
    # use the exact rational lower kink for slope updates by changing
    # the cap down to a multiple of the slope in the caller.
    best=I;last=0
    for t,s,m in sorted(knots):
        I+=D*(t-last)
        D+=s*m
        best=min(I,best);last=t
    assert D==E and I==last*E
    return best
def contracts(keys):
    rows={}
    o=max(M[j]/T[k]/(beta*g[j]/g[-1])**(6-k) for j in range(N) for k in range(7))

    chord=down(log_bounds(1+eta*chi*max(z.W))[0]/(chi*max(z.W)))
    def success(u):return chord*min(split([Q(0)]+[v-z.old for v in z.W],u)[1])

    cp=[bern(L,t) for t in cap]
    lmin=list(map(lo,L))
    assert min(L)>0 and T[0]==1 and sorted(T)==T and sorted(L)==L
    for k in keys:
        inp=read(k)
        rate=Q(inp['rho'])
        xx=rate/beta
        mass=M[0]+o*xx/(1-xx)*(1+U/(1-rate))
        r=inp['r'];al=Q(inp['al'])
        c=list(map(Q,inp['c']))
        a=list(map(Q,inp.get('exit',init)))
        assert len(c)==N and min(c)>0 and 0<al<Q(1,2) and type(r)==int
        J,ell,P=tilted(r,rate,a)
        gain=bonus(k,True)
        H=[min(J*(1-1/T[t])+r*al*(L[j]-L[t]) for t in range(j+1)) for j in range(7)]
        assert 0<=min(H)<=max(H)<=J
        peak=[b+r*m*(t-L[0]) for b,m,t in zip(c,M,cp)]
        entry=peak[0]/2-P[0]-2*mass*ell
        assert entry>1 and Q('.002')-max(peak)*(1-2*al)/(2*1000000001)>Q('.0001')
        rows[k]=(r,c,al,gain,lo(al),hi(al),list(map(lo,H)),list(map(hi,H)),list(map(lo,P)),list(map(hi,P)),
                 [lo(b+r*m*t) for b,m,t in zip(c,M,cp)],[hi(b+r*m*t) for b,m,t in zip(c,M,cp)],[],[],entry,rate/rho,[])
    for i in range(N):
        top=band(i,0)[1];last=top
        cells=[]
        for j in range(N):
            u,h,b,f=band(i,j)
            assert last==h
            last=u
            amount=lo(M[i]*(bern(S,h)-bern(S,u))/6)
            width=(h-u)/6
            mass=lo(width*f)
            tr=x/b**6
            for part in range(6):
                end=h-width*part
                bs=basis(b*end)
                mark=dot(bs,lmin)//E
                cells.append((j,amount,mass,lo(tr),hi(tr),bs,lo(M[j]),hi(M[j]),mark,end,f))
        assert last==0
        @lru_cache(None)
        def ok(w):return lo(M[i]*success(w))
        for k,row in rows.items():
            r,c,alpha,gain,a,ap,h,hp,P,Pp,C,Cp,gaps,covers,entry,scale,surpluses=row
            upsc=hi(scale);downsc=lo(scale)
            items=[];bad=need=0;credits=[]
            for j,A,m,t,tp,bs,w,wp,l,end,f in cells:
                t=t*downsc//E
                tp=-(-tp*upsc//E)
                # Each basis coordinate is rounded down by < 1/E.
                upperloss=l+sum(lmin)//E+11
                G=C[j]+(-r*wp*upperloss)//E
                Gp=Cp[j]-r*w*l//E
                assert Gp>=G>0
                Y=((E-ap)*G)//E-Pp[j]+w*dot(bs,h)//E**2
                Yp=-(-(E-a)*Gp//E)-P[j]-(-wp*(dot(bs,hp)+sum(hp))//E**2)
                y=t*Y//E
                yp=-(-tp*Yp//E)
                slope=-(-tp*(E-2*a)*Gp//E**2)
                assert min(A,m,y,slope)>0 and yp>=y
                d0=min(m,A*E//slope)
                assert d0>0
                cap0=(A*E//d0)*d0
                items.append((cap0,d0,y))
                credits.append(y-slope)
                if slope>y:
                    bad=max(bad,yp)
                    need=max(need,slope-y)
            const=lo(M[i]*(S[0]+gain-cp[i]))
            gap=Q((ramp(items)+E*const)*r,E**2)-c[i]
            assert alpha*gap>Q('.0001'),(i,k,float(gap))
            gaps.append(gap)
            if need>0:
                low=Q(0);high=top
                for _ in range(13):
                    mid=(low+high)/2
                    if ok(mid)>=need:high=mid
                    else:low=mid
                assert ok(high)>=need
                cover=0
                credit=0
                for item,(_,_,y),gain0 in zip(cells,items,credits,strict=True):
                    j,A,m,t,tp,bs,w,wp,l,end,f=item
                    if y>bad and end>high:
                        assert gain0>=0
                        used=min(m,lo(f*(end-high)))
                        cover+=used
                        credit+=used*gain0
                spare=credit+need*(cover-E)
                assert spare>0,(k,i,cover/E,spare/E**2)
                surpluses.append(Q(spare,E**2))
                covers.append(Q(cover,E))
        if i%20==0:print('through state',i,flush=True)
    for k,row in rows.items():
        print('verified',k,'r',row[0],'cells',6*N*N,'gap floor 1e-6',min(row[12])*10**6//1,'cover floor 1e-6',min(row[13])*10**6//1,'entry floor',row[14]//1,'rate',row[15]*rho,'H4 surplus floor 1e-8',min(row[16])*10**8//1,flush=True)
if __name__=='__main__': contracts(list(map(int,sys.argv[1:])) or keys0)
