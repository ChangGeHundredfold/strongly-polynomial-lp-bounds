"""Derive the history expenses of the five 27-state and two 12-state rows."""
from pathlib import Path
from fractions import Fraction as Q
import json
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
cert = here.parent / "certificates"
profiles = cert / "sign_profiles"
sys.path[:0] = [str(here), str(cert)]
import envelopes as env
from round50_sign.frontier.check import up, log_bounds, refine, envelope, int_probs, evalb
from round54_core.floors import costs

def read(path):
    return json.loads(path.read_text())

def verify(tag, entry_only=False):
    terminal = tag in ("S7", "S5")
    if terminal:
        data = read(profiles / (tag+".json"))
        src = data["source"]
        header = src[1].split()
        g = list(map(Q,src[2].split()))
        F = [list(map(Q,line.split())) for line in src[3:]]
        exits = read(profiles/"exits.json")[tag]
        opts = dict(parts=4,mesh=5,ratio=Q(11,10),depth=12)
    else:
        data = read(cert/"related_work"/"switching"/"trim"/(tag+".base"))
        header = data["header"]
        g = list(map(Q,data["g"]))
        F = [list(map(Q,line.split())) for line in (profiles/"bands27.txt").read_text().splitlines()]
        prefix = cert/"round56_sign"/"ledger"/"up12"
        exits = prefix.with_suffix(".cfg").read_text().split()[:2]+prefix.with_suffix(".deep").read_text().split()
        opts = dict(parts=2,mesh=3,ratio=Q(23,20),depth=9)
    q,n,_,B,d,rho,eta,U,*_ = map(Q,header)
    assert q in (4,5,6) and n in (12,27)
    q,n,r = int(q),int(n),data["r"]
    M,T,P = [list(map(Q,data[s])) for s in ("M","T","P")]
    assert g[0]==1 and len(g)==len(M)==len(P)==len(F)==n and len(T)==q+1
    assert all(len(row)==n and 0<min(row)<=max(row)<=1 for row in F)
    Z = 1+(B-1)*d
    beta = B/Z
    x = rho/beta
    assert x==Q(data["x"])
    def band(i,j):
        lo = (Z*g[i]/g[j+1]-1)/(B-1) if j+1<n else Q(0)
        hi = (Z*g[i]/g[j]-1)/(B-1)
        b = beta*g[j]/g[i]
        return lo,hi,b,F[i][j]*U/g[i],(1/b-lo)/(1-lo)
    states = range(n)
    caps = [[max(M[j]/T[k]/band(i,j)[2]**(q-k) for k in range(q+1))
             for j in states] for i in states]
    O = list(map(max,caps))
    D = [max(caps[i][j]*F[i][j] for j in states) for i in states]
    J,floor = costs(r,list(map(Q,exits)),up,log_bounds)
    assert J[0]==Q(data["J0"]) and len(J)==50 and floor>0
    nominal = M[0]+max(O)*x/(1-x)*(1+U/(1-rho))
    loss = list(map(Q,data["loss_coeff"]))
    extra = M[0]*(evalb(loss,Q(data["cap"][0]))-loss[0])
    rows = {tag:data}
    if tag in ("c7","t10"):
        variant = tag+("_8" if tag=="c7" else "_11")
        rows[variant] = read(cert/"related_work"/"switching"/"trim"/(variant+".row"))
    for name,row in rows.items():
        assert 0<row["r"]<=r
        gap = (Q(row["c"][0])+row["r"]*extra)/2-P[0]-2*nominal*floor
        print(name,"entry margin rounded down to millionths",gap*10**6//1,flush=True)
        assert gap>Q(".0001")
    if entry_only:
        return
    seg = env.bound(q,r,n,band,F,M,T,max(O),max(D),x,rho,g,U,**opts)
    for i in states:
        cases = [[] for _ in range(6)]
        for j in states:
            lo,hi,b,f,t = band(i,j)
            refine(q,lo,hi,b,T,M[j],f,cases)
            for a in (q,q+1):
                for k,(l,h) in enumerate(zip(int_probs(a,lo),int_probs(a,hi),strict=True)):
                    z = t**(a-k)
                    if a==q:
                        cases[0].append((z*O[j],(h-l)*f))
                        cases[1].append((z*f*O[j],h-l))
                    else:
                        cases[2].append((z*D[j],(h-l)*f))
        E = [envelope(c,r) for c in cases]
        first = x*(E[4]+E[5])
        second = x*x*(E[0]+E[1])+x*U*rho/g[i]*E[2]
        detail = [row[i] for row in seg]
        detail[0] = min(first,detail[0])
        detail[1] = min(second,detail[1])
        expense = M[i]*(J[0]+r*eta*Q('1e-8'))+sum(a*b for a,b in zip(detail,J[1:],strict=True))
        assert up(expense+Q('.002'))==P[i], (tag,i,float(expense+Q('.002')-P[i]))
    print("PASS: rebuilt",tag,n,"expenses at probe cap",r,flush=True)

if __name__ == "__main__":
    for tag in [s for s in sys.argv[1:] if s!="--entry"] or ["S5","S7","c7","c9","t10"]:
        verify(tag, "--entry" in sys.argv)
