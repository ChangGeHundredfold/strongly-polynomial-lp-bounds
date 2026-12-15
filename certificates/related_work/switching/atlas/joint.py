"""Combine the renewal exit choices with the ordered history accounting."""
import sys
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parent))
from suffix import book,nu,source,bk,Q,root,fmt,patch
sys.path.insert(0,str(root/'related_work/renewal'))
import reprice as rp
assert rp.a is source and rp.bk is bk
if not __debug__:raise RuntimeError("enable assertions")
base=source.tilted_row.__wrapped__
@lru_cache(None)
def newrow(k,mode):
    rec=rp.load(k)
    with patch.object(source,'read',lambda j:rec if k==j else None):
        row=base(k,mode)
    return row

if __name__=='__main__':
    if '--check' in sys.argv:
        with patch.multiple(rp.v,read=rp.load,tilted=rp.fee):
            rp.v.contracts(rp.v.keys0)
    with patch.object(source,'tilted_row',newrow),patch.object(bk,'row',newrow):
        for mo in (False,True):
            old,_=source.tryplan(list(reversed(source.keys0)),mo)
            crit,t,g=book(mo,detail=True)
            assert crit<old
            print('old',fmt(old,15),'gain',fmt(old-crit,15),'trial ceiling at 29',fmt(33-crit,15))
            print('audit at 29.421 slack',fmt(book(mo,target='29.421')[2]-1,14))
            for p in (Q('3.598'),Q('3.59'),Q(3),Q(2),Q(1)):
                c,t,g=book(mo,p,compact=True,detail=p==Q('3.598'))
                assert t<29
                print('S7 short',fmt(p,4),'T',fmt(t,8),'cutoff',fmt(29+p-c,15),'slack',fmt(g-1,18))
