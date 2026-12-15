"""Compare both mass certificates, reprice exact local rows and invert historical caps."""
import json,sys
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'related_work/switching/atlas'))
from joint import source,bk,book,base,fmt,patch,Q,rp,lru_cache
v=rp.v
if not __debug__:raise RuntimeError("enable assertions")
folder=here/'rows'
real=root/'round71_sign'
cache=json.loads((real/'full.cache').read_text())
assert len(cache)==49 and all(len(r)==79 and min(r)>=0 for r in cache)
full=[[Q(r[i],10**18) for r in cache] for i in range(79)]
common=[[min(x,y) for x,y in zip(f,u,strict=True)] for f,u in zip(full,v.R,strict=True)]
old=rp.opt
updated=list(map(Q,(real/'sharper.cfg').read_text().split()[:2]+(real/'sharper.deep').read_text().split()))
assert len(updated)==50 and len(old)==50
ks=tuple(v.keys0)
def show():
    pair=[(x,y) for r,b in zip(full,v.R) for x,y in zip(r,b)]
    print('masses',len(pair),'full lower',sum(x<y for x,y in pair),'group lower',sum(x>y for x,y in pair))
    for r in (v.R,full,common):
        with patch.object(v,'R',r):
            J,ell,z=rp.fee(111339,v.rho,v.init)
            print('reference P(0),P(78)',float(z[0]),float(z[-1]))
@lru_cache(None)
def read(k):
    o=json.loads((folder/f'k{k}.json').read_text())
    assert o['k']==k in ks and type(o['r'])==int and o['r']%2 and 1<o['r']<=111339
    assert v.rho<=Q(o['rho'])<1 and list(map(Q,o['exit'])) in (old,updated,v.init)
    return o
@lru_cache(None)
def row(k,mo):
    with patch.object(source,'read',read):
        rec=base(k,mo)
    return rec
def check():
    with patch.multiple(v,R=common,read=read,tilted=rp.fee):
        v.contracts(ks)
def plan(keys,mo,target=None,p=Q(4),detail=False,short=False):
    with patch.multiple(source,keys0=sorted(keys),tilted_row=row),patch.object(bk,'row',row):
        return book(mo,p,target,detail,compact=short)
def ledger():
    for mo in (False,True):
        for choice in ([12],[12,15],[12,15,17],[12,14,15,18],[12,13,14,15,17,18,19],ks):
            val,T,G=plan(choice,mo)
            print('reduced',mo,choice,fmt(T,8),fmt(G-1,15))
        val,T,G=plan(ks,mo,detail=True)
        print('trial threshold',fmt(33-val,14))
        for p in (Q('3.57'),Q('3.58'),Q('3.585'),Q('3.59')):
            print('if trial',p,'T',fmt(plan(ks,mo,p=p)[1],8))
if __name__=='__main__':
    show()
    if '--check' in sys.argv:check()
    if '--only' not in sys.argv:ledger()
