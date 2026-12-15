"""Separate, conditional ledger for finite-memory and standard runs in one prefix."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from final71 import *
source_dir=root/'round72_sign'
sys.path.insert(0,str(source_dir))
import check72 as mem
assert mem.v is v and mem.bk is a.bk
first=[14,15,*range(17,26)]
last=[12,13]
@lru_cache(None)
def hybrid(k,moment):
    assert not moment
    if k in first:return mem.speed('main',k)
    with patch.object(a.source,'read',updated):return a.base(k,False)
def run():
    if '--ledger' not in sys.argv:
        mem.verify('main',first,mem.table())
        with patch.multiple(v,R=profile(),read=updated,bonus=increase,tilted=a.rp.fee):
            v.contracts(last)
    with patch.object(a,'row',hybrid):
        for kk in [[12,15],[12,15,20],sorted(first+last)]:
            c,t,g=a.plan(kk,False,detail=len(kk)>3)
            print('candidate',kk,'T',a.fmt(t,8),'threshold',a.fmt(c,14),'trial threshold',a.fmt(33-c,14))
            if len(kk)>3:
                assert t<Q('29.40734020')
                print('at 29.407 surplus',a.fmt(a.plan(kk,False,target=Q('29.407'))[2]-1,14))
                for p in [Q('3.59'),Q('3.58')]:
                    b,tt,gg=a.plan(kk,False,p=p)
                    assert tt==t+p-4 and gg==g
                    print('hypothetical root',p,'T',a.fmt(tt,8))
if __name__=='__main__':run()
