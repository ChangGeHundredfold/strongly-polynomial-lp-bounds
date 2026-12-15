"""Bid upper bounds for positive tilts using individually checked exit numerators."""
import joined as jd
from joined import altv as v,a,bk,Q,here,sys,json,patch
from functools import lru_cache
from fine import read as reference
folder=here/'reprice'
opt=reference(23)[3]
def fee(r,rate,table):
    assert 1<r<=111339 and r%2 and v.rho<=rate<1
    assert len(table)==50 and min(table)>0 and max(table)<r
    t=rate/v.rho
    rat=[t**i for i in range(1,50)]
    rat[-1]*=(1-v.x)/(1-v.x*t)*(1-v.rho)/(1-rate)
    b,ell=v.costs(r,table,v.up,v.log_bounds)
    p=[v.up(m*(b[0]+r*v.eta*Q('1e-8'))+sum(t*e*y for t,e,y in zip(row,rat,b[1:],strict=True))+Q('.002')) for m,row in zip(v.M,v.R)]
    return b[0],ell,p
original=jd.read
def load(k):
    alt=json.loads((folder/f'k{k}.json').read_text())
    old=original(k)
    assert old['k']==alt['k']==k and old['rho']==alt['rho']
    assert alt['r']<=old['r'] and list(map(Q,alt.get('exit',v.init))) in [opt,v.init]
    return alt
def make(ks):
    import tilt as t
    import numpy as np
    folder.mkdir(exist_ok=True)
    def evaluate(k):
        rec=jd.read(k)
        rate=float(rec['rho']);al=float(rec['al'])
        p=t.make(k)
        w=np.array(v.R,dtype=float)
        f=rate/float(v.rho)
        factors=f**np.arange(1,50)
        factors[-1]*=(1-float(v.rho))/(1-rate)*(float(v.beta)-float(v.rho))/(float(v.beta)-rate)
        w=w*factors
        ans=rec
        @lru_cache(None)
        def ff(r,tau):
            s=np.array(opt,float)/r
            u=s.copy()
            for i in range(49):
                if i>0:u[i]*=-np.expm1(-r*u[i-1])
                u[i]/=(1-u[i])
            u[48]=max(u[48],s[-1]/(1-s[-1]))
            toll=-np.log(s)
            toll[1:]+=r*u[:49]
            return w@toll[1:]+.002
        p.a0=float(opt[0])
        for aa in [al,al-.0009,al+.0009]:
            hi=ans['r']-2
            low=hi-300
            def check(r):
                return t.check(p,r,aa,rate,slack=.025)
            with patch.object(t,'fees',ff):
                c=check(hi)
                if c is None:continue
                while hi-low>2:
                    mid=low+2*((hi-low)//4)
                    c2=check(mid)
                    if c2 is not None:hi=mid;c=c2
                    else:low=mid
            ans=dict(k=k,r=hi,al=f'{aa:.10f}',rho=rec['rho'],exit=list(map(str,opt)),c=[f'{q:.8f}' for q in c])
        print(k,rec['r']-ans['r'],ans['al'],ans['r'],flush=True)
        (folder/f'k{k}.json').write_text(json.dumps(ans)+'\n')
    for k in ks:evaluate(k)
if __name__=='__main__':
    if '--make' in sys.argv:make([int(q) for q in sys.argv[1:] if not q.startswith('--')] or v.keys0)
    else:
        if '--check' in sys.argv:
            with patch.multiple(v,read=load,tilted=fee):v.contracts(v.keys0)
        # Keep the old-file reader available while replacing the pricing callback.
        original=jd.read
        with patch.object(jd,'read',load):jd.show()
