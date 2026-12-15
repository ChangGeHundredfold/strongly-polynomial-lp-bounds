"""Ordered suffix accounting. No float arithmetic or rate fitting."""
import sys
from pathlib import Path
from fractions import Fraction as Q
from unittest.mock import patch
root=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(root/'round70_pricing'))
import account as source
bk=source.bk
nu=bk.nu
if not __debug__:raise RuntimeError("assertions disabled")
def fmt(x,n=12):
    return bk.show(x,n)
def suffix(c,rows,i):
    # At the right endpoint invert the integrated absolute cap.
    need=rows[c[i][0]][0]+5
    L=Q(0)
    for j in range(i,-1,-1):
        t,p=c[j]
        h=rows[t][2]
        assert 0<h<1
        if j==0 or (c[j-1][1]-p)*h>=need:
            L+=need/h
            assert L-4>=4
            return L-4,t
        dx=c[j-1][1]-p
        assert dx>0
        L+=dx
        need-=dx*h
    raise AssertionError
def book(moment=False,trial=Q(4),target=None,detail=False,top=25,compact=False):
    keys=[k for k in reversed(source.keys0) if k<=top]
    with patch.object(bk,'row',source.tilted_row):
        tags,rows=bk.plan(keys,moment)
    width=max(Q(2),trial) if compact else Q(4)
    assert width<=4
    def price(t):
        return Q(bk.pricing(t if type(t)==int else bk.arity(t)))
    c=[(t,price(t)+2*nu) for t in tags]
    # At a larger price the S7 length decreases. Its history need
    # decreases since all preceding slopes are larger.
    assert all(rows[t][2]>rows['S7'][2] for t in tags)
    def ok(p):
        cc=c+[('S7',p)]
        mu,_=suffix(cc,rows,len(c))
        return p>=max(6,Q('2.5')+(mu+nu)/2)+nu
    unit=10**12
    a,b=6*unit,7*unit
    while a+1<b:
        m=(a+b)//2
        if ok(Q(m,unit)):b=m
        else:a=m
    assert not ok(Q(a,unit)) and ok(Q(b,unit))
    price7=6+3*nu if compact else Q(b,unit)
    c+= [('S7',price7),('S5',6+2*nu),('W4',6+nu)]
    tailmass=sum((p-q)*rows[t][1] for (_,p),(t,q) in zip(c,c[1:]))
    crit=trial+c[0][1]+(1-tailmass)/rows[keys[0]][1]
    T=Q(target) if target else bk.ceil(crit+Q('1e-18'),8)
    X=G=peak=Q(0)
    if detail:
        print('moment',moment,'trial',fmt(trial,4),'T',fmt(T,8),'threshold',fmt(crit,15))
        print('row width X slope growth-rate cutoff-row mu_end mu_safe need price')
    for i,(t,p) in enumerate(c):
        q,v,h=rows[t]
        mu_end,j=suffix(c,rows,i)
        # Bound ALL possible births, not just the endpoint. For S7,
        # shifting left replaces the smallest slope by larger slopes.
        if t=="S7":
            mu=mu_end
        elif t not in tags:
            # The last three segments together have width <=1+nu.
            # Charge up to 2 units at their minimum, then use the prefix.
            assert c[len(tags)-1][1]-p<=2
            h0=min(rows[a][2] for a in tags)
            h1=min(rows[a][2] for a in ("S7","S5","W4"))
            mu=2+(q+5-2*h1)/h0-4
            assert h1<h0 and mu>=mu_end
        else:
            mu=Q(q+5)/min(rows[t0][2] for t0,_ in c[:i+1])-4
            assert mu>=mu_end
        x=T-trial-p-X
        assert x>0
        X+=x
        assert 4<=mu and mu+nu+4<13
        if t=='c7':assert X-x>13
        peak=max(peak,mu+nu)
        high=t in tags
        hcost=(3 if high and t!='c7' else Q('2.5'))+(mu+nu)/2
        if compact and t=='S7':
            hcost=max(6, (1+width+mu+nu)/2,2+(mu+nu)/2,2+width)

        required=max(6,q+1,hcost,price(t) if high else 0)+(2 if high else 1)*nu
        assert required<=p and trial+X+p==T
        G+=x*v
        if detail: print(t,*map(fmt,(x,X,h,v)),j,*map(fmt,(mu_end,mu,required,p)))
    extra={'stage':Q(24),'maps':16+peak,'build':14+peak,
           'read':8+peak+max(6,3+(6+peak)/2),'labels':trial+X+6,'learn':Q(6),'front':Q(9)}
    assert G==1+(T-crit)*rows[keys[0]][1] and G>1
    assert max(extra.values())<T
    if detail:
        print('extras',' '.join(t+'='+fmt(a) for t,a in extra.items()))
        print('G-1',G-1,fmt(G-1,18),'OK')
    return crit,T,G
if __name__=='__main__':
    for mo in [False,True]:
        with patch.object(bk,'row',source.tilted_row):
            old,_=source.tryplan(list(reversed(source.keys0)),mo)
        crit,T,G=book(mo,detail=True)
        print('old',fmt(old,15),'gain',fmt(old-crit,15),'trial ceiling at 29',fmt(33-crit,15))
        assert old>crit
        for p in (Q('3.576'),Q('3.5'),Q(3),Q(2),Q(1)):
            _,t,g=book(mo,p)
            print('root',fmt(p,4),'T',fmt(t,8),'slack',fmt(g-1,18))
            assert t<29
        for p in [Q("3.598"),Q("3.59"),Q(3),Q(2),Q(1)]:
            c,t,g=book(mo,p,compact=True,detail=p==Q('3.598'))
            print("reduced S7",fmt(p,4),"T",fmt(t,8),"cutoff",fmt(29+p-c,15),"slack",fmt(g-1,18))
            if p<=Q("3.59"):assert t<29
