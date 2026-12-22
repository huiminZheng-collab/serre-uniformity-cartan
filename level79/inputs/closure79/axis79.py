from points79 import *
from math import lcm
import numpy as np
I=(1,0,0,1)
def flat(x):return list(map(int,x.to_list()))
def sq(M):return mm(M,M)
def tr(M):return (M[0]+M[3])%p
def det(M):return (M[0]*M[3]-M[1]*M[2])%p
def normJ(J):return min(J,tuple((-x)%p for x in J))
def gridmat(U,V,A):
    grid={};ux=[mul(i,U,A) for i in range(p)];vy=[mul(i,V,A) for i in range(p)]
    for i,P in enumerate(ux):
        for j,Q in enumerate(vy):grid[pt_add(P,Q,A)]=i,j
    assert len(grid)==p*p
    def mat(f):
        a,c=grid[f(U)];b,d=grid[f(V)];return a,b,c,d
    return mat
def divisions(R,A,B,N=16):
    x=R.gen();f=x**3+A*x+B
    odd={1:R(1),3:3*x**4+6*A*x**2+12*B*x-A*A}
    even={2:x**6+5*A*x**4+20*B*x**3-5*A*A*x**2-4*A*B*x-8*B**2-A**3}
    odd[5]=16*f*f*even[2]-odd[3]**3
    even[4]=odd[3]*(odd[5]-even[2]**2)
    odd[7]=odd[5]*odd[3]**3-16*f*f*even[2]**3
    even[6]=even[2]*(4*f*even[4]-odd[5]**2)
    odd[9]=16*f*f*even[4]*even[2]**3-odd[3]*odd[5]**3
    even[8]=odd[5]*(odd[7]*even[2]**2-odd[3]*even[4]**2)
    odd[11]=odd[7]*odd[5]**3-16*f*f*even[2]*even[4]**3
    even[10]=even[4]*(even[6]*even[2]**2-odd[5]**2)
    odd[13]=16*f*f*even[6]*even[4]**3-odd[5]*odd[7]**3
    even[12]=even[4]*(even[6]*odd[5]**2-even[2]*odd[7]**2)
    odd[15]=odd[9]*odd[7]**3-16*f*f*odd[5]*even[6]**3
    even[14]=odd[7]*(odd[9]*even[4]**2-odd[5]*even[6]**2)
    even[16]=even[6]*(even[8]*odd[7]**2-even[4]*odd[9]**2)
    for n in (12,14,16):
        assert even[n].degree()==(n*n-4)//2,(n,even[n].degree())
    return odd,even
def velu_data(A,B,kernel):
    f=lambda a:a**3+A*a+B
    C=[(a,2*(3*a*a+A),2*f(a)) for a in kernel]
    c=A-5*sum(t for _,t,_ in C);e=B-7*sum(w+a*t for a,t,w in C)
    return C,c,e
def make_endo(A,B,C,c,e):
    v=B*c/(A*e)
    assert v*v*c==A and v*v*v*e==B and v.is_square()
    u=v.sqrt()
    def endo(P):
        a,b=P;g=a;h=1
        for z,t,w in C:
            inv=1/(a-z);g+=t*inv+w*inv*inv;h-=t*inv*inv+2*w*inv**3
        X,Y=v*g,u**3*b*h
        assert Y**2==X**3+A*X+B
        return X,Y
    return endo
def model(j,delta,D):
    if D==-3:return delta**2*0,delta**3
    if D==-4:return delta**2,delta*0
    k=j/(j-1728);return -3*k*delta**2,-2*k*delta**3
def split_torsion(K,A,B,seed):
    degree=K.degree();assert degree%4==0 and (q*q-1)%p==0
    rng=Random(seed);iota=K(3).sqrt()
    def new():
        for retry in range(500):
            x=K(rng.randrange(q))+iota*rng.randrange(q);y=x**3+A*x+B
            if not y.is_square():continue
            P=mul((q*q-1)//p,(x,y.sqrt()),A)
            if P is not None:
                assert mul(p,P,A) is None
                assert P[0].frobenius(2)==P[0] and P[1].frobenius(2) in (P[1],-P[1])
                return P
        raise ValueError('no supersingular torsion point')
    U=new()
    for _ in range(50):
        V=new()
        if not any(V==mul(i,U,A) for i in range(1,p)):break
    ep=-prime_function(U,V,A)/prime_function(V,U,A)
    assert ep!=1 and ep**p==1 and ep.frobenius()==ep
    return U,V,int(ep),gridmat(U,V,A)
def raw_step(A,B,kernel,ell):
    C=[(a,(1 if ell==2 else 2)*(3*a*a+A),(2 if ell==2 else 4)*(a**3+A*a+B)) for a in kernel]
    c=A-5*sum(t for _,t,_ in C);e=B-7*sum(w+a*t for a,t,w in C)
    def raw(P):
        a,b=P;g=a;h=1
        for z,t,w in C:
            inv=1/(a-z);g+=t*inv+w*inv*inv;h-=t*inv*inv+2*w*inv**3
        return g,b*h
    return c,e,raw
def finish_iso(A,B,c,e,raw):
    v=B*c/(A*e);assert v*v*c==A and v*v*v*e==B and v.is_square();u=v.sqrt()
    def endo(P):
        x,y=raw(P);X,Y=v*x,u**3*y
        assert Y**2==X**3+A*X+B
        return X,Y
    return endo
def chain_223(R,A,B,mat,cmtrace=0):
    x=R.gen();f=x**3+A*x+B
    roots2=[a for a,m in f.roots()];assert len(roots2)==3
    psi3=3*x**4+6*A*x**2+12*B*x-A*A;roots3=[a for a,m in psi3.roots()];assert len(roots3)==4
    good=[];attempts=[]
    for a in roots2:
        A1,B1,F1=raw_step(A,B,(a,),2)
        f1=x**3+A1*x+B1
        for b in [z for z,m in f1.roots()]:
            A2,B2,F2=raw_step(A1,B1,(b,),2)
            f2=x**3+A2*x+B2;d3=3*x**4+6*A2*x**2+12*B2*x-A2*A2
            for c in [z for z,m in d3.roots()]:
                A3,B3,F3=raw_step(A2,B2,(c,),3)
                raw=lambda P,F1=F1,F2=F2,F3=F3:F3(F2(F1(P)))
                if A**3*B3*B3!=A3**3*B*B:continue
                endo=finish_iso(A,B,A3,B3,raw);M=mat(endo);attempts.append((tr(M),det(M)))
                if tr(M)==cmtrace:good.append((M,endo,[flat(a),flat(b),flat(c)]))
    print('chain selfmap traces',attempts,flush=True)
    return good
def setup(D,h,t,cmtrace=0,seed=0,degree_multiple=1):
    assert D==-48 and cmtrace==0
    print('axis setup',D,'requested degree multiple',degree_multiple,flush=True)
    if pow(D%q,(q-1)//2,q)==q-1:
        assert len(h)==3 and h[2]==1 and t==0
        K=fq_default_ctx(q,(12 if D in (-48,-32) else 4)*degree_multiple,'z',fq_type='FQ_NMOD');R=fq_default_poly_ctx(K)
        a=-h[1]*pow(2,-1,q)%q;b=next(j for j in range(1,(q+1)//2) if (3*j*j-a*a+h[0])%q==0)
        j=K(a)+K(3).sqrt()*b;k=j/(j-1728);delta=K(3).sqrt();A,B=-3*k*delta**2,-2*k*delta**3
        U,V,ep,mat=split_torsion(K,A,B,20261222+seed-D)
        e=r=ch=None
    else:
        K,R,j,delta,U,V,ep,e,r,ch=points(D,h,t,degree_multiple)
        A,B=model(j,delta,D);mat=gridmat(U,V,A)
    print('axis torsion field',D,K.degree(),flush=True)
    N={-48:12,-32:12,-44:12,-56:14,-55:14,-52:14,-40:14,-31:14,-20:14,-64:16}[D]
    if D in (-48,-32,-44):
        print('axis Velu 2-2-3 chain',D,'field',K.degree(),flush=True)
        good=chain_223(R,A,B,mat,cmtrace)
    else:
        odd,even=divisions(R,A,B,N);poly=even[N]
        print('axis division factoring',D,N,'field',K.degree(),flush=True)
        fac=poly.factor()[1]
        print('axis division factors',D,[(f.degree(),m) for f,m in fac],flush=True)
        if sum(f.degree()*m for f,m in fac)!=poly.degree() or any(m!=1 for f,m in fac):raise AssertionError('division squarefree')
        multiple=lcm(*[f.degree() for f,m in fac])
        if multiple>1:return setup(D,h,t,cmtrace,seed,degree_multiple*multiple)
        roots=[a for a,m in poly.roots()];assert len(roots)==poly.degree()
        kernels={}
        for a in roots:
            y=(a**3+A*a+B).sqrt();R0=(a,y)
            if mul(N,R0,A) is not None:continue
            xs=tuple(sorted({flat(mul(i,R0,A)[0]) for i in range(1,N) if mul(i,R0,A)[1]!=0},key=lambda z:tuple(z)))
            kernels[xs]=R0
        assert len(kernels)==24,(D,len(kernels))
        good=[]
        for xs in kernels:
            C=[K(z) for z in xs];C,c,e=velu_data(A,B,C)
            if A**3*e*e!=c**3*B*B:continue
            endo=make_endo(A,B,C,c,e);M=mat(endo)
            assert det(M)==N
            if tr(M)==cmtrace:good.append((M,endo,xs))
    assert len(good) in ((1,) if cmtrace==0 else (1,2)),(D,cmtrace,len(good))
    Hs=[]
    for M,endo,xs in good:
        H=tuple((2*x-cmtrace*y)%p for x,y in zip(M,(cmtrace,0,0,cmtrace)))
        print('axis candidate',D,'M',M,'H',H,'H2',sq(H),'det',det(M),'tr',tr(M),flush=True)
        assert tr(H)==0 and sq(H)==(D%p,0,0,D%p)
        Hs.append((H,endo,xs))
    H=Hs[0][0]
    if len(Hs)==2:assert Hs[0][0]==tuple((-x)%p for x in Hs[1][0])
    marks={'Y':[],'O':[]}
    for a in range(p):
        for b in range(1,p):
            c=(nu-a*a)*pow(b,-1,p)%p;J=(a,b,c,-a%p)
            if normJ(J)!=J:continue
            if mm(J,H)==mm(H,J):marks['Y'].append(J)
            if mm(J,H)==tuple((-x)%p for x in mm(H,J)):marks['O'].append(J)
    expected=39 if pow(D%p,(p-1)//2,p)==1 else 40
    assert len(marks['O'])==expected and len(marks['Y'])==int(expected==40)
    info=dict(D=D,n=N,cmtrace=cmtrace,class_factor=h,frobenius_trace=t,j=flat(j),delta=flat(delta),U=list(map(flat,U)),V=list(map(flat,V)),pair=ep,H=H,marks=marks,degree=K.degree())
    print('axis',D,'degree',K.degree(),'H',H,'marks',len(marks['Y']),len(marks['O']),flush=True)
    return K,R,j,delta,U,V,ep,info,mat
