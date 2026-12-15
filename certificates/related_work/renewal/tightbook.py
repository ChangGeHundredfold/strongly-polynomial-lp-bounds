"""Reprice the short-record tail and explicitly replay the whole schedule.
The local group cap is 111339, the physical arity is still six.
"""
from model import *
import combo as cb
from schedule import nu,pricing,arity,down as fl,up as ceil,show
book=cb.book
keys=[25,24,23,22,21,20,19,18,17,15,14,13,12]
@lru_cache(None)
def row(k,moment):
    a=json.loads((here/'tight'/f'k{k}.json').read_text())
    r=a['r']
    assert a['tight'] and 1<r<=111231 and r%2
    q0,r0,b,e,t,l=cb.data['tuned']
    assert (q0,b,e,t)==(6,B,d,rho)
    return cb.rate('tuned',r,moment)
def plan(K,moment):
    rows={k:row(k,moment) for k in K}
    tags=K+book.suffix
    rows.update({j:cb.head(j,moment) for j in book.suffix})
    rows.update(cb.tail(moment))
    assert all(rows[a][1]>rows[b][1] for a,b in zip(tags,tags[1:]))
    return tags,rows
cb.head=lru_cache(None)(cb.head)
cb.tail=lru_cache(None)(cb.tail)
def solve(K,moment,H=None,verbose=False,rootcost=Q(4),target=None):
    tags,rows=plan(K,moment)
    if H is None:H=rows[K[0]][2]
    assert 0<H<=rows[K[0]][2]<1
    C=[(t,Q(pricing(t if type(t)==int else arity(t)))+2*nu) for t in tags]
    cost=sum(max(0,H-rows[t][2])*(p-q) for (_,p),(t,q) in zip(C,C[1:]))
    g=H-rows['S7'][2]
    assert g>0
    price=ceil((H+10+cost+C[-1][1]*g+3*nu*H)/(2*H+g))
    C.extend([('S7',price),('S5',6+2*nu),('W4',6+nu)])
    tailmass=sum((a-b)*rows[t][1] for (_,a),(t,b) in zip(C,C[1:]))
    crit=rootcost+C[0][1]+(1-tailmass)/rows[K[0]][1]
    T=Q(target) if target else ceil(crit+Q('1e-18'),8)
    X=G=E=top=Q(0)
    if verbose:
        print('moment',moment,'root',show(rootcost),'T',show(T,8),'threshold',show(crit,14),'history H',show(H))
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
    assert G==1+(T-crit)*rows[K[0]][1] and G>1 and max(extra.values())<T
    if verbose:
        for key,u in extra.items():print(key,show(u))
        print('G-1',G-1,show(G-1,18),'OK')
    return crit,G
def main():
    for mo in (False,True):
        cand=[]
        for top in (12,14,15,18,21,22,23,24,25):
            ks=[i for i in keys if i<=top]
            tags,rows=plan(ks,mo)
            h0=rows[ks[0]][2]
            with patch.multiple(book,price_row=row,head=cb.head,tail=cb.tail):
                assert book.calc(ks,mo)==solve(ks,mo)
            val,H=min((solve(ks,mo,H)[0],H) for H in {rows[t][2] for t in tags if rows[t][2]<=h0})
            print('cost cap',top,'inherited',show(solve(ks,mo)[0],14),'adapted',show(val,14),'H',show(H))
            cand.append((val,H,ks))
        val,H,ks=min(cand)
        solve(ks,mo,H,True)
        print('root threshold',show(33-val,14))
        # Only a diagnostic under a smaller hypothetical trial count.
        crit,G=solve(ks,mo,H,rootcost=Q('3.57'),target='28.9996')
        print('counterfactual root 3.57 then',show(crit,14),'at T 28.9996 growth surplus',show(G-1,14))
        for t in (12,15,25):
            kk=[k for k in ks if k<=t]
            hint={12:'29.44',15:'29.432',25:'29.43'}[t]
            crit,G=solve(kk,mo,min(H,row(t,mo)[2]),target=hint)
            print('audit',t,'cap',hint,'G-1',show(G-1,14))
if __name__=='__main__':main()
