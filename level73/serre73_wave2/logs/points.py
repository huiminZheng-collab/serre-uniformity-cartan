import sys,json,os
from pathlib import Path
from random import Random
from functools import lru_cache
from time import monotonic
from concurrent.futures import ProcessPoolExecutor
os.environ["OPENBLAS_NUM_THREADS"]="1"
from flint import nmod_mat,fq_default_poly_ctx,fq_default_ctx
if not __debug__:raise RuntimeError('No -O')
root=Path(__file__).resolve().parent
base=root.parent/'curve'
p,q=73,293
contexts=[]
def read(path):return json.loads(path.read_bytes())
chosen=read(base/'chosen.json') if (base/'chosen.json').exists() else []
basis=read(base/'basis.json')['C'] if (base/'basis.json').exists() else None
cases=read(root/'cases.json')
def pt_add(P,Q,A):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u:
        if y==-v:return None
        c=(3*x*x+A)/(2*y)
    else:c=(y-v)/(x-u)
    h=c*c-x-u
    return h,c*(x-h)-y
def mul(n,P,A):
    Q=None
    while n:
        if n&1:Q=pt_add(Q,P,A)
        P=pt_add(P,P,A)
        n//=2
    return Q
def prime_function(P,Q,A):
    """Evaluate a function of divisor 73[P]-73[O] at Q along +P,+P,... ."""
    x,y=P;u,v=Q
    R=P
    num=den=x**0
    for i in range(1,p-1):
        slope=(3*x*x+A)/(2*y) if i==1 else (R[1]-y)/(R[0]-x)
        num*=v-y-slope*(u-x)
        R=pt_add(R,P,A)
        den*=u-R[0]
    assert R==(x,-y)
    return num*(u-x)/den
def mm(A,B):
    a,b,c,d=A;e,f,g,h=B
    return ((a*e+b*g)%p,(a*f+b*h)%p,(c*e+d*g)%p,(c*f+d*h)%p)
def neg(M):return tuple((-a)%p for a in M)
def matrix_order(M):
    v=M
    for k in range(1,p+2):
        if v==(1,0,0,1):return k
        v=mm(M,v)
    raise ValueError('bad order')
def lift(ring,A,B,pt,prec):
    """Lift 73-torsion via the split 32+41, then construct E_1 via 36+37."""
    x0,y0=pt
    x=ring([x0])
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
        m=min(2*k,prec)
        y=ypart(x,m)
        P=x,y
        Z=add(P,P,m)[0]
        T=add(Z,P,m)[0]
        R=add(Z,Z,m)[0]
        T=add(add(R,R,m)[0],P,m)[0]
        for i in range(3):R=add(R,R,m)[0]
        S=add(R,T,m)[0]
        diff=R[0]-S[0]
        assert not diff.truncate(k)
        x=x-diff.mul_low(y,m).mul_low((32*R[1]-41*S[1]).inverse_series_trunc(m),m)
        k=m
    one=x,ypart(x,prec)
    pts=[None,one];sums=[None,ring([0])]
    for i in range(2,38):
        P,s=add(pts[-1],one,prec)
        pts.append(P)
        sums.append(sums[-1]+s)
    assert pts[36][0]==pts[37][0] and pts[36][1]==-pts[37][1]
    e=-(sums[36]+sums[37])/73
    return pts,[None]+[sums[i]+i*e for i in range(1,37)]
def points(D,h,t):
    d=len(h)-1
    F=(t%p,1,p-1,0)
    e=matrix_order(F)
    assert (q**d-1)%p==0
    twist=(e%2==0)
    r=e//2 if twist else e
    L=d*r
    K=fq_default_ctx(q,L,'s',fq_type='FQ_NMOD')
    ring=fq_default_poly_ctx(K)
    contexts.append((K,ring))
    j=min((x for x,n in ring(h).roots()),key=lambda x:tuple(map(int,x.to_list())))
    assert all(j!=j.frobenius(i) for i in range(1,d)) and j==j.frobenius(d)
    rng=Random(26653-D+h[0])
    def draw():return K([rng.randrange(q) for _ in range(L)])
    delta=K(1)
    if twist:
        while delta.is_square():delta=draw()
    if D==-3:a,b=K(0),delta**3
    elif D==-4:a,b=delta**2,K(0)
    else:
        k=j/(j-1728)
        a,b=-3*k*delta**2,-2*k*delta**3
    tr0,tr=2,t
    for i in range(1,r):tr0,tr=tr,t*tr-q**d*tr0
    N=q**L+1+(tr if twist else -tr)
    assert N%(p*p)==0
    while N%p==0:N//=p
    corr=delta**(-((q**d-1)//2))
    def frob(P):return P[0].frobenius(d)*corr**2,P[1].frobenius(d)*corr**3
    while True:
        V=None
        while V is None:
            x=draw();yy=x**3+a*x+b
            if yy.is_square():V=mul(N,(x,yy.sqrt()),a)
        while (P:=mul(p,V,a)) is not None:V=P
        W=frob(V)
        if all(mul(i,V,a)[0]!=W[0] for i in range(1,37)):break
    assert W[1]**2==W[0]**3+a*W[0]+b
    assert frob(W)==pt_add(mul(t%p,W,a),mul(72,V,a),a)
    # U and V span a Cartan basis. The column matrix is [U,V]=[W,V] T.
    ch=next(c for c in range(1,p) if (c*c*(t*t-4)-5)%p==0)
    J=(t*ch%p,2*ch%p,-2*ch%p,-t*ch%p)
    T=J[1],0,J[3],1
    assert mm(J,T)==mm(T,(0,1,5,0))
    U=pt_add(mul(T[0],W,a),mul(T[2],V,a),a)
    eps=-prime_function(U,V,a)/prime_function(V,U,a)
    assert eps**p==1 and eps!=1 and eps.frobenius()==eps
    ep=int(eps)


    return K,ring,j,delta,U,V,ep,e,r,ch
def times(a,b):
    u,v=a;x,y=b
    return (u*y+v*x)%p,(5*u*x+v*y)%p
def prepare(D,h,t,prec):
    K,ring,j,delta,U,V,ep,e,r,ch=points(D,h,t)
    if D==-3:A,B=ring([0,delta**2]),ring([delta**3])
    elif D==-4:A,B=ring([delta**2]),ring([0,delta**3])
    else:
        Z=ring([j,1])
        k=Z.mul_low((Z-1728).inverse_series_trunc(prec),prec)
        A,B=-3*k*delta**2,-2*k*delta**3
    PU,EU=lift(ring,A,B,U,prec);PV,EV=lift(ring,A,B,V,prec)
    # Avoid cycles of FLINT objects through a self-referential function cache.
    @lru_cache(None)
    def Epos(c,f):
        if c==0:return EV[f]
        if f==0:return EU[c]
        x,y=PU[c]
        v,wv=PV[min(f,p-f)]
        if f>36:wv=-wv
        e2=EV[f] if f<=36 else -EV[p-f]
        return EU[c]+e2+(wv-y).mul_low((v-x).inverse_series_trunc(prec),prec)
    def E1(c,f):
        if c>36 or (not c and f>36):return -Epos(-c%p,-f%p)
        return Epos(c,f)
    E1.cache_clear=Epos.cache_clear
    fr=(pow(2*ch,-1,p),t*pow(2,-1,p)%p)
    labels={(u,v) for u in range(p) for v in range(p)}-{(0,0)}
    reps=[]
    while labels:
        a=min(labels);b=a
        for _ in range(e):
            labels.remove(b);b=times(fr,b)
        assert a==b
        reps.append(a)
    return K,ring,j,delta,ep,e,r,reps,E1
def lin(K,f):
    d=K.degree()
    return nmod_mat([list(map(int,f(K.gen()**j).to_list())) for j in range(d)],q)
def row(D,h,t):
    start=monotonic()
    prec=3 if D==-3 else 2 if D==-4 else 1
    K,ring,j,delta,ep,e,r,reps,E1=prepare(D,h,t,prec)
    d=len(h)-1
    assert d==1
    chars=[pow(ep,i,q) for i in range(p)]
    sums={}
    for b,k in chosen:
        if b in sums:continue
        acc=[K.zero() for _ in range(p)]
        for u in reps:
            nm=(u[1]*u[1]-5*u[0]*u[0])%p
            s=E1(*u).mul_low(E1(*times((1,b),u))+E1(*times((-1,b),u)),prec)
            acc[nm]+=s[prec-1]
        sums[b]=[(2 if e!=r else 1)*int((x/delta).trace())%q for x in acc]
    vals=[sum(sums[b][a]*(chars[k*a%p]+chars[-k*a%p]) for a in range(1,p)) for b,k in chosen]
    v=next(x for x in vals if x!=0)
    out=[x*pow(v,-1,q)%q for x in vals]
    jj=int(j)
    print(D,jj,t,'order',e,'orbit reps',len(reps),'row',out[:5],round(monotonic()-start,2),flush=True)
    return [jj,out]

if __name__=='__main__':
    assert len(chosen)==228
    cent={};inner={}
    for D,s,sg,H,fac in cases:
        rows=[row(D,h,t) for h,t in fac]
        if len(H)==2:cent[D]=rows[0][1]
        else:inner[D]=rows
    (root/'centers.json').write_text(json.dumps(cent))
    (root/'inners.json').write_text(json.dumps(inner))
