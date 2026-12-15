"""Run with -B. This path imports no numerical solver."""
import json,sys
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'related_work/clearance'))
import layer as a
from layer import Q,v,patch,lru_cache
if not __debug__:raise RuntimeError('Enable assertions')
def profile():
    p=json.loads((here/'profile.json').read_text())
    assert list(map(Q,p['step']))==v.S and list(map(Q,p['loss']))==v.L
    assert len(p['tab'])==49 and all(len(z)==79 and min(z)>=0 for z in p['tab'])
    return [[Q(row[i],10**19) for row in p['tab']] for i in range(79)]
@lru_cache(None)
def chosen(k):
    t=json.loads((here/'rows'/f'p{k}.json').read_text())
    assert k==t['k'] and k in v.keys0
    assert 7<=t['r']<=111339 and t['r']%2==1 and type(t['r'])==int
    assert v.rho<=Q(t['rho'])<1 and list(map(Q,t['exit'])) in (a.old,a.updated,v.init)
    return t
def ledger(ks):
    for mo in [False,True]:
        for sub in [[12],[12,15],[12,15,18],ks]:
            if not set(sub).issubset(ks):continue
            c,t,g=a.plan(sub,mo,detail=(sub==ks))
            print('computed',mo,sub,'T',a.fmt(t,8),'surplus',a.fmt(g-1,16),'trial threshold',a.fmt(33-c,14))
            if sub==ks:
                for target in ['29.42','29.417','29.416','29.415','29.414','29.413','29.41']:
                    if Q(target)>c:print('round',target,'gain',a.fmt(a.plan(sub,mo,target=target)[2]-1,14))
def run():
    ks=tuple(map(int,[z for z in sys.argv[1:] if z.isdigit()])) or a.ks
    r=profile()
    assert len(r)==79
    print('bucket comparisons',sum(x<y for f,g in zip(r,a.common,strict=True) for x,y in zip(f,g,strict=True)))
    with patch.multiple(v,R=r,read=chosen,tilted=a.rp.fee),patch.object(a,'read',chosen):
        if '--ledger' not in sys.argv:v.contracts(ks)
        if '--local' not in sys.argv:ledger(ks)
if __name__=='__main__':run()
