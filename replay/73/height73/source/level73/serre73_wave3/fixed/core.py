"""Linear systems on Xns+(73) at 293. Based on the level 71 preparation, with saved rank witnesses."""
from pathlib import Path
import sys,json,time
work=Path(__file__).resolve().parent
wave=work.parent.parent/'serre73_wave2'
sys.path.insert(0,str(wave/'curve'))
from forms import *
import numpy as np
from random import Random
start=time.monotonic()
def say(*a):print(round(time.monotonic()-start,1),*a,flush=True)
def get(p):return json.loads(Path(p).read_bytes())
def put(p,x):(work/p).write_text(json.dumps(x,separators=(',',':')))
def data(p):return get(work/p)
def lin(v,W):return sum((int(a)*t for a,t in zip(v,W) if a),po([]))
def dot(u,v):return sum(int(a)*int(b) for a,b in zip(u,v))%q
def cols(F,n):
    def r(f):
        v=list(map(int,f.truncate(n).coeffs()))
        return v+[0]*(n-len(v))
    return mat([r(f) for f in F]).transpose()
def pick(X,idx):return mat([X[j] for j in idx])
def left(A):
    i=piv(A.transpose())
    assert len(i)==A.ncols()
    return (i,pick(A.tolist(),i).inv())
def solve(M,b):return M[1]*pick(b.tolist(),M[0])
def cusp(a,n):
    f=work.parent/'third_audit'/f'cusp{a}.bin'
    if not f.exists() or f.stat().st_size<456*n:
        say('fresh cusp',a,n)
        return base(a,n)
    R=np.fromfile(f,dtype='<u2').reshape(228,-1)
    assert R.shape[1]>=n
    return [po(v.tolist()) for v in R[:,:n]]
N=1261
dat=read('basis.json')
C,A=mat(dat['C']),dat['A']
def setup(force=False):
    global W,U,V,R2,R3,P,T
    W=cusp(1,N)
    assert W==base(1,N)
    assert cols(W,421).rank()==228
    def span(H,k,n,d):
        ps=[(i,j) for i in range(k) for j in range(len(H)) if H is not W or i<=j]
        u=[W[i].mul_low(H[j],N) for i,j in ps]
        ind=piv(cols(u,n))
        say('rank',len(ind),'target',d)
        assert len(ind)==d
        return [ps[i] for i in ind],[u[i] for i in ind]
    if force or not (work/'powers.json').exists():
        P,U=span(W,10,841,648)
        T,V=span(U,6,1261,1068)
        put('powers.json',[P,T])
    else:
        P,T=data('powers.json')
        U=[W[i].mul_low(W[j],N) for i,j in P]
        V=[W[i].mul_low(U[j],N) for i,j in T]
    R2=left(cols(U,841))
    R3=left(cols(V,N))
    assert len(P)==648 and len(T)==1068
    say('M,2M,3M independent',len(W),len(U),len(V))
if __name__=='__main__':setup(True)
