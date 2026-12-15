"""Rational proof for the two-state-index envelope. Floats propose a matrix only."""
from envelope import *
here=Path(__file__).resolve().parent
def matrices(z):
    M,D=table(z)
    g=powerclip(Q(1001,1000),z)
    D=[[max(d,ceilq(m/g)) for d,m in zip(row,src,strict=True)] for row,src in zip(D,M,strict=True)]
    assert g<=(Q(1001,1000)**z)
    assert all(0<=d<=m and m<=g*d for sm,sd in zip(M,D,strict=True) for m,d in zip(sm,sd,strict=True))
    assert all(sum(row)<=base for row in D)
    return M,D,g
def suggest(z,steps=18):
    import numpy as np
    m,d,g=matrices(z)
    M,D=[np.array(b,dtype=float)/base for b in (m,d)]
    def H(x):
        idx=np.argsort(-x)
        w=M[:,idx]
        return np.minimum(w,np.maximum(0,1-w.cumsum(axis=1)+w))@x[idx]
    def action(A):
        x=D@A
        left=np.array([H(u) for u in x])
        right=D@np.array([H(u) for u in A])
        return np.minimum(left,right)
    x=np.ones((N,N))
    for _ in range(steps):
        y=np.maximum(action(x),action(x.T))
        x=y/y.max()
    return np.rint(x*10**11).astype('int64').tolist()
def times(M,x):
    order=sorted(range(N),key=x.__getitem__,reverse=True)
    V=[]
    for row in M:
        r=base;s=0
        for j in order:
            t=min(r,row[j])
            s+=x[j]*t
            r-=t
            if not r:break
        V.append(s)
    return V
def left_times(M,X):
    return [list(row) for row in zip(*(times(M,col) for col in zip(*X,strict=True)),strict=True)]
def right_times(X,M):
    return [times(M,row) for row in X]
def certificate(z,X):
    M,D,g=matrices(z)
    assert len(X)==N and all(len(u)==N for u in X)
    assert all(type(r)==int and r>0 for row in X for r in row)
    val=Q(0)
    for Y in (X,list(map(list,zip(*X,strict=True)))):
        a1=left_times(D,right_times(Y,M))
        a2=right_times(left_times(D,Y),M)
        val=max(val,max(Q(min(a1[i][j],a2[i][j]),base**2*X[i][j]) for i in range(N) for j in range(N)))
    C=Q(ceilq(val*10**12),10**12)
    assert 1/g<=C<1
    assert Q(max(map(max,X)),min(map(min,X)))<Q('2.628')
    print('tensor order',z,'C',C,'potential ratio',max(map(max,X))/min(map(min,X)))
    return C
if __name__=='__main__':
    z=8000
    path=here/'potential.json'
    if '--design' in sys.argv:
        vals=suggest(z)
        path.write_text(json.dumps(vals,separators=(',',':')),encoding='utf-8')
    certificate(z,json.loads(path.read_text()))
