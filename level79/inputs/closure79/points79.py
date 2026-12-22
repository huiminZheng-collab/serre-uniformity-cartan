import sys,json,os
from pathlib import Path
from random import Random
from functools import lru_cache
from time import monotonic
os.environ['OPENBLAS_NUM_THREADS']='1'
from flint import nmod_mat,fq_default_poly_ctx,fq_default_ctx
if not __debug__:raise RuntimeError('No -O')
root=Path(__file__).resolve().parent
p,q=79,317;nu=3;half=40
chosen=json.loads((root/'chosen.json').read_bytes())
basis=json.loads((root/'basis.json').read_bytes())['C']

def read(path):return json.loads(Path(path).read_bytes())
def pt_add(P,Q,A):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u:
        if y==-v:return None
        c=(3*x*x+A)/(2*y)
    else:c=(y-v)/(x-u)
    h=c*c-x-u;return h,c*(x-h)-y
def mul(n,P,A):
    Q=None
    while n:
        if n&1:Q=pt_add(Q,P,A)
        P=pt_add(P,P,A);n//=2
    return Q
def prime_function(P,Q,A):
    x,y=P;u,v=Q;R=P;num=den=x**0
    for i in range(1,p-1):
        slope=(3*x*x+A)/(2*y) if i==1 else (R[1]-y)/(R[0]-x)
        num*=v-y-slope*(u-x);R=pt_add(R,P,A);den*=u-R[0]
    assert R==(x,-y)
    return num*(u-x)/den
def mm(A,B):
    a,b,c,d=A;e,f,g,h=B
    return ((a*e+b*g)%p,(a*f+b*h)%p,(c*e+d*g)%p,(c*f+d*h)%p)
def matrix_order(M):
    v=M
    for k in range(1,p+2):
        if v==(1,0,0,1):return k
        v=mm(M,v)
    raise ValueError('bad order')
def lift(ring,A,B,pt,prec):
    x0,y0=pt;x=ring([x0])
    def ypart(x,m):
        tr=x.mul_low(x,m).mul_low(x,m)+A.mul_low(x,m)+B.truncate(m)
        return (tr/(y0*y0)).sqrt_trunc(m)*y0
    def add(P,Q,m):
        u,v=P
        if P is Q:s=(3*u.mul_low(u,m)+A.truncate(m)).mul_low((2*v).inverse_series_trunc(m),m)
        else:s=(Q[1]-v).mul_low((Q[0]-u).inverse_series_trunc(m),m)
        x3=s.mul_low(s,m)-u-Q[0]
        return (x3,s.mul_low(u-x3,m)-v),s
    k=1
    while k<prec:
        m=min(2*k,prec);y=ypart(x,m);P=x,y
        Z=add(P,P,m)[0];T=add(Z,P,m)[0];R=add(Z,Z,m)[0]
        T=add(add(add(R,R,m)[0],R,m)[0],T,m)[0]
        for i in range(3):R=add(R,R,m)[0]
        S=add(R,T,m)[0];diff=R[0]-S[0];assert not diff.truncate(k)
        x=x-diff.mul_low(y,m).mul_low((32*R[1]-47*S[1]).inverse_series_trunc(m),m);k=m
    one=x,ypart(x,prec);pts=[None,one];sums=[None,ring([0])]
    for i in range(2,41):
        P,s=add(pts[-1],one,prec);pts.append(P);sums.append(sums[-1]+s)
    assert pts[39][0]==pts[40][0] and pts[39][1]==-pts[40][1]
    e=-(sums[39]+sums[40])/p
    return pts,[None]+[sums[i]+i*e for i in range(1,40)]
