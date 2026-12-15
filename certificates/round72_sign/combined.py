"""Joint pricing/ungrouped transport audit. No numerical optimization."""
from pathlib import Path
import sys,json
from unittest.mock import patch
folder=Path(__file__).resolve().parent
base=folder.parent/'round70_pricing'
sys.path.insert(0,str(base))
import account as ac
import verify as verifier
from account import bk,Q,keys0,show
if not __debug__:raise RuntimeError('enable assertions')
def table():
    pre=folder.parent/'round71_sign'
    tab=json.loads((pre/'full.cache').read_text())
    assert len(tab)==49 and all(len(row)==79 and min(row)>0 for row in tab)
    u=[[Q(row[i],10**18) for row in tab] for i in range(79)]
    assert all(a<b for r,s in zip(u,verifier.R,strict=True) for a,b in zip(r,s,strict=True))
    s,l=json.loads((pre.parent/'round70_sign/p0.cache').read_text())
    assert list(map(Q,s))==verifier.S and list(map(Q,l))==verifier.L
    assert verifier.T[0]==1 and verifier.r0==111339 and verifier.N==79
    print('charge cache strictly smaller in',sum(map(len,tab)),'entries',flush=True)
    return u
def run(check=True):
    tab=table()
    with patch.multiple(verifier,R=tab,home=folder),patch.object(bk,'row',ac.tilted_row):
        if check:verifier.contracts(keys0)
        for mo in (False,True):
            print('moment',mo,flush=True)
            crit=ac.test(mo)
            assert crit<Q('29.41882531' if mo else '29.42078802')
            print('total',show(bk.ceil(crit+Q('1e-18'),8),8),flush=True)
if __name__=='__main__':run('--ledger' not in sys.argv)
