"""Find all degree-13 self-maps of the supersingular models; evaluate the Eisenstein coordinates."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
wave=here.parent.parent/'serre73_wave2'
sys.path.insert(0,str(wave/'logs'))
from points import *
from flint import fmpz_mod_poly_ctx
import numpy as np
K=fq_default_ctx(modulus=fmpz_mod_poly_ctx(q)([-2,0,1]),var='i',fq_type='FQ_NMOD')
R=fq_default_poly_ctx(K);X=R.gen()
def pack(x):return list(map(int,x.to_list()))
def psi13(a,b):
    f=X**3+a*X+b
    Y=4*f # psi_2^2
    m=3*X**4+6*a*X**2+12*b*X-a*a
    n=2*(X**6+5*a*X**4+20*b*X**3-5*a*a*X**2-4*a*b*X-8*b*b-a**3) # psi4 / psi2
    t=n*Y**2-m**3 # psi5
    z=m*(t-n**2) # psi6 / psi2
    w=t*m**3-Y**2*n**3 # psi7
    h=Y**2*n*(z*m**2-t**2)*z**3-t*w**3
    assert h.degree()==84 and h[84]==13
    return h
def conjugate(M):return (M[3],-M[1]%p,-M[2]%p,M[0])
def aclass(M):return min(M,neg(M))
def iso(a,b,P,Q):
    d={}
    for i in range(p):
        V=mul(i,P,a)
        for k in range(p):
            d[V]=i,k
            V=pt_add(V,Q,a)
    assert len(d)==p*p
    h=psi13(a,b)
    fac=h.factor()[1]
    assert pow(q,6,13)==12 and all(pow(q,i,13) not in (1,12) for i in range(1,6))
    assert len(fac)==14 and all(m==1 and r.degree()==6 for r,m in fac)
    out=[]
    for r,m in fac:
        # Newton sums of x-coordinates, one from each pair up to sign
        s1=-r[5];s2=-r[5]*s1-2*r[4];s3=-r[5]*s2-r[4]*s1-3*r[3]
        c=a-5*(6*s2+12*a)
        e=b-7*(10*s3+6*a*s1+24*b)
        if a**3*e**2!=c**3*b**2:continue
        v=b*c/(a*e)
        assert v**2*c==a and v**3*e==b and v.is_square()
        u=v.sqrt()
        dr=r.derivative()
        f=(13*X-2*s1)*r**2-(6*X**2+2*a)*dr*r+4*(X**3+a*X+b)*(dr**2-dr.derivative()*r)
        dy=f.derivative()*r-2*f*dr
        assert (X**3+a*X+b)*dy**2 == f**3+c*f*r**4+e*r**6
        def act(V):
            x,y=V
            return (v*f(x)/r(x)**2,u**3*y*dy(x)/r(x)**3)
        i,k=d[act(P)];j,l=d[act(Q)]
        M=i,j,k,l
        assert (i*l-j*k)%p==13
        t=(i+l)%p
        if t>36:t=p-t;M=neg(M)
        assert t*t<52
        H=tuple((2*e-t*c)%p for e,c in zip(M,(1,0,0,1)))
        out.append(dict(kernel=[pack(v) for v in r.coeffs()], trace=t, M=M, H=aclass(H)))
    return out
def marks(D,H):
    inner=[];outer=[]
    for a in range(p):
        for b in range(1,37):
            J=a,b,(5-a*a)*pow(b,-1,p)%p,-a%p
            if mm(J,H)==mm(H,J):inner.append(J)
            if mm(J,H)==neg(mm(H,J)):outer.append(J)
    assert len(inner)==1 and len(outer)==37
    return [('Y',inner[0])]+([('O',x) for x in outer] if D==-52 else [])
def model(j):
    # Models in packets.json have trace -2q over F_{q^2}; twist to +2q
    k=j/(j-1728)
    delta=K.gen()
    assert not delta.is_square()
    a,b=-3*k*delta**2,-2*k*delta**3
    rng=Random(457+pack(j)[0])
    def draw():
        while True:
            x=K([rng.randrange(q),rng.randrange(q)])
            f=x**3+a*x+b
            if not f.is_square():continue
            P=mul(4,(x,f.sqrt()),a)
            assert mul(p,P,a) is None
            if P is not None:return P
    P=draw()
    Q=draw()
    while Q[0] in {mul(i,P,a)[0] for i in range(1,37)}:Q=draw()
    ep=-prime_function(P,Q,a)/prime_function(Q,P,a)
    assert ep**p==1 and ep!=1 and ep.frobenius()==ep
    return a,b,P,Q,int(ep),delta
packets=read(wave/'divisors'/'packets.json')
def systems():
    for D in [-52,-51]:
        for rec in packets[str(D)]:
            j=K(rec['j'])
            a,b,P,Q,ep,delta=model(j)
            ks=iso(a,b,P,Q)
            t=1 if D==-51 else 0
            good=[x for x in ks if x['trace']==t]
            assert len(good)==(2 if t else 1)
            if t:
                assert conjugate(good[0]['M'])==good[1]['M']
            H,={x['H'] for x in good}
            assert mm(H,H)==(D%p,0,0,D%p)
            print(D,j,'traces',[x['trace'] for x in ks],'H',H,flush=True)
            lab=dict(j=pack(j),D=D,delta=pack(delta),P=list(map(pack,P)),Q=list(map(pack,Q)),ep=ep,ks=ks,H=H)
            yield lab,rec,j,delta,P,Q,ep,marks(D,H)
def forms(j,delta,P,Q,N):
    Z=R([j,1])
    k=Z.mul_low((Z-1728).inverse_series_trunc(N),N)
    A,B=-3*k*delta**2,-2*k*delta**3
    U,E=lift(R,A,B,P,N);V,G=lift(R,A,B,Q,N)
    def term(i,k):
        if not i:return G[k]
        if not k:return E[i]
        t=1 if k<=36 else -1
        x,y=U[i];u,w=V[min(k,p-k)]
        return E[i]+t*G[min(k,p-k)]+(t*w-y).mul_low((u-x).inverse_series_trunc(N),N)
    return [term(int(i),int(k)) for i,k in zip(vi,vk)]
vi,vk=np.array([(i,k) for i in range(37) for k in range(0 if i else 1,p if i else 37)]).T
labels=np.zeros((p,p),dtype=np.int64)
labels[vi,vk]=np.arange(1,len(vi)+1)
labels[-vi,-vk]=-labels[vi,vk]
rs=np.array(sorted(set(r for r,w in chosen)))[:,None]
def image(J):
    a,b,c,d=J
    x,y=(a*vi+b*vk)%p,(c*vi+d*vk)%p
    m=(vi*y-vk*x)%p
    m=np.minimum(m,p-m)
    h=labels[(rs*vi+x)%p,(rs*vk+y)%p]
    k=labels[(rs*vi-x)%p,(rs*vk-y)%p]
    assert m.min()==1 and not np.any(h==0) and not np.any(k==0) and np.all(np.bincount(m)[1:]==74)
    return m,h,k
def synthesis(ep):
    ch=[pow(ep,i,q) for i in range(p)]
    return np.array([[2*(ch[w*m%p]+ch[-w*m%p])%q if r==s else 0 for s in rs[:,0] for m in range(1,37)] for r,w in chosen],dtype=np.int64)
def accum(m,bands):
    return np.stack([np.bincount(m,weights=w,minlength=37)[1:] for w in bands]).ravel().astype(np.int64)%q
def coord(ep,J,U,V):
    m,h,k=image(J)
    def pair(L):return np.sign(h)*L[abs(h)-1]+np.sign(k)*L[abs(k)-1]
    W=pair(U);Z=pair(V)
    a,b=accum(m,U*W+2*V*Z),accum(m,U*Z+V*W)
    T=synthesis(ep)
    return T@a%q,T@b%q
def normalize(a,b):
    h=next(i for i in range(len(a)) if a[i] or b[i])
    d=pow(int(a[h]**2-2*b[h]**2),-1,q)
    return np.stack([(a*a[h]-2*b*b[h])*d%q,(b*a[h]-a*b[h])*d%q],axis=-1).tolist()
def main():
    tic=monotonic()
    rows=[];info=[]
    for lab,rec,j,delta,P,Q,ep,items in systems():
        info.append(lab)
        E=forms(j,delta,P,Q,1)
        U,V=np.array([pack(f[0]) for f in E]).T
        for kind,J in items:
            a,b=coord(ep,J,U,V)
            c=normalize(a,b)
            assert any(y for x,y in c)==(lab['D']==-52)
            rows.append(dict(D=lab['D'],kind=kind,j=pack(j),axis=J,coord=c))
        print('done',j,'total',len(rows),'time',monotonic()-tic,flush=True)
    assert len({str(u['coord']) for u in rows})==40
    for name,data in [('axes13',info),('coords13',rows)]:
        path=here/(name+'.json')
        src=json.dumps(data)
        if path.exists():assert read(path)==json.loads(src)
        else:path.write_text(src)
if __name__=='__main__':main()
