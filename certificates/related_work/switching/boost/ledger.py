"""Recompute the direct and optional moment budgets. No floating-point optimizer."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import read
from market import q,r0,B,d,rho,Q,raw,budget as audit,beta
from schedule import tail,head,down,up,show,nu,pricing,arity
if not __debug__:raise RuntimeError("enable assertions")
suffix=['t10_11','t10','c9','c7_8','c7']
def price_row(k,moment):
    r=read(k)[0]
    assert r<=r0 and r>1 and r%2 and r*rho>beta**7
    v,vu,h,hu=audit.rate((q,Q(r),B,d,rho))
    if moment:
        v=Q(raw['moment'])*audit.log_interval(Q(r0))[0]/audit.log_interval(Q(r))[1]
        assert v>vu
    return (6,down(v),down(h))
def calc(keys,moment=False,verbose=False,target=None,rootcost=Q(4)):
    rows={k:price_row(k,moment) for k in keys}
    rows.update({t:head(t,moment) for t in suffix})
    rows.update(tail(moment))
    tags=keys+suffix
    assert all(rows[a][1]>rows[b][1] for a,b in zip(tags,tags[1:]))
    H=rows[keys[0]][2]
    C=[(t,Q(pricing(t if type(t)==int else arity(t)))+2*nu) for t in tags]
    # The t10 rows can have h>H, discard any history surplus.
    cost=sum(max(0,H-rows[t][2])*(p-q) for (_,p),(t,q) in zip(C,C[1:]))
    g=H-rows['S7'][2]
    price=up((H+10+cost+C[-1][1]*g+3*nu*H)/(2*H+g))
    C.extend([('S7',price),('S5',6+2*nu),('W4',6+nu)])
    tailmass=sum((a-b)*rows[t][1] for (_,a),(t,b) in zip(C,C[1:]))
    crit=rootcost+C[0][1]+(1-tailmass)/rows[keys[0]][1]
    T=Q(target) if target else up(crit+Q('1e-18'),8)
    X=G=E=top=Q(0)
    if verbose:
        print('moment',moment,'root',show(rootcost),'T',show(T,8),'threshold',show(crit,14))
        print('row   x   X   v   h   mu   need   cost')
    for i,(t,c) in enumerate(C):
        q0,v,h=rows[t]
        x=T-rootcost-c-X
        X+=x
        E+=x*max(0,H-h)
        mu=(q0+5+E)/H-4
        top=max(top,mu+nu)
        high=t in tags
        slope=Q(3) if high and t!='c7' else Q('2.5')
        base=pricing(t if type(t)==int else arity(t)) if high else 6
        need=max(slope+(mu+nu)/2,6,q0+1,base)+(2 if high else 1)*nu
        assert x>0 and need<=c and X+c+rootcost==T and 4<=mu and mu+nu+4<13
        if t=='c7':assert X-x>13
        if verbose:print(t,*[show(j) for j in (x,X,v,h,mu,need,c)])
        G+=v*x
    extra={'setup':Q(24),'map':16+top,'static build':14+top,'static read':8+top+max(6,3+(6+top)/2),'labels':rootcost+X+6,'learn':Q(6),'front':Q(9)}
    assert G==1+(T-crit)*rows[keys[0]][1] and G>1 and max(extra.values())<T
    if verbose:
        for key,u in extra.items():print(key,show(u))
        print('G-1',G-1,show(G-1,18),'OK')
    return crit,G
if __name__=='__main__':
    for moment in (False,True):
        for k in (12,14,15,18,22,25):
            keys=[i for i in range(k,11,-1) if i!=16]
            print('max k',k,'threshold',show(calc(keys,moment)[0],14))
        crit,_=calc(keys,moment,True)
        print('required trial exponent below',show(33-crit))
    print('only a target for a different trial bound')
    print('at root exponent 3.56',show(calc(keys,rootcost=Q('3.56'))[0]))
