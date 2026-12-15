"""Reprice all 14 rows using local copies of the two span extensions."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check71 import *
ks=tuple(range(12,26))
previous=v.bonus
@lru_cache(None)
def updated(k):
    if k not in (12,16):return chosen(k)
    z=json.loads((here/f'p{k}.json').read_text())
    assert z['k']==k and type(z['r'])==int and 7<=z['r']<=111339 and z['r']%2
    assert v.rho<=Q(z['rho'])<1 and list(map(Q,z['exit']))==a.updated
    return z
@lru_cache(None)
def increase(k,show=False):
    if k not in (12,16):return previous(k,show)
    with patch.multiple(v.fee,src=v.z.src,here=here):
        return v.fee.price('shrink_'+str(k),(v.T,v.cap),show)
def run():
    B=v.B;Z=v.Z
    with patch.multiple(v,R=profile(),read=updated,bonus=increase,tilted=a.rp.fee),patch.object(a,'read',updated):
        assert all(0<=increase(k)<Q('.000042') for k in ks)
        if '--ledger' not in sys.argv:v.contracts(ks)
        a.row.cache_clear()
        for mo in (False,True):
            c,T,G=a.plan(ks,mo,detail=True)
            assert T==Q('29.41365808' if mo else '29.41562016')
            print('critical trial exponent',a.fmt(33-c,14))
            for choice,goal in [([12,15],Q('29.419')), (ks,Q('29.414' if mo else '29.416'))]:
                _,val,g=a.plan(choice,mo,target=goal)
                assert val==goal and g>1
                print('simple',mo,len(choice),a.fmt(goal,3),'surplus',a.fmt(g-1,14))
            # Feed the tested schedule smaller *hypothetical* trial budgets.
            for limit in [Q('3.58'),Q('3.586')]:
                z,t,g=a.plan(ks,mo,p=limit)
                assert z==c+limit-4 and g==G and t==T+limit-4
                print('only if trial cost',limit,'T',a.fmt(t,8),'slack',a.fmt(g-1,14))
            top=a.row(24,mo)[1]
            print('at T=29 omit width at k=25; only a fixed suffix diagnostic')
            c0,_,_=a.plan(ks[:-1],mo)
            print('truncated growth',a.fmt(1-(c0-29)*top,14),'deficit',a.fmt((c0-29)*top,14))
    a.row.cache_clear()
if __name__=='__main__':run()
