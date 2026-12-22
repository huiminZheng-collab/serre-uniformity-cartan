"""CM axes and marked points on X_ns^+(73), q=293. The selected model has Frob_q^2=[-q]."""
import sys, json
from pathlib import Path
home=Path(__file__).resolve().parent
wave=home.parents[1]/'serre73_wave2'
sys.path.insert(0,str(wave/'logs'))
from points import *
import numpy as np
if not __debug__:raise ValueError('enable assertions')
def flat(x): return list(map(int,x.to_list()))
def sq(M):return mm(M,M)
def tr(M):return (M[0]+M[3])%p
def det(M):return (M[0]*M[3]-M[1]*M[2])%p
def normJ(J):return min(J,neg(J))
def inv2(M):return tuple(int(x*pow(det(M),-1,p)%p) for x in (M[3],-M[1],-M[2],M[0]))
I=(1,0,0,1)
def split_torsion(K,A,B,seed):
    q4=K.degree()
    assert q4==4 and (q*q-1)%(p*p)!=0 and (q*q-1)%p==0
    r=Random(seed)
    def new():
        for retry in range(500):
            x=K([r.randrange(q)for i in range(q4)])
            y=x**3+A*x+B
            if not y.is_square():continue
            P=mul((q*q-1)//p,(x,y.sqrt()),A)
            if P is not None:
                assert mul(p,P,A) is None
                assert tuple(c.frobenius(2)for c in P)==(P[0],-P[1])
                return P
        raise ValueError
    U=new()
    for _ in range(50):
        V=new()
        if not any(V==mul(i,U,A)for i in range(1,p)):break
    ep=-prime_function(U,V,A)/prime_function(V,U,A)
    assert ep!=1 and ep**p==1 and ep.frobenius()==ep
    grid={}
    ux=[mul(i,U,A)for i in range(p)]
    vy=[mul(i,V,A)for i in range(p)]
    for i,P in enumerate(ux):
        for j,Q in enumerate(vy):grid[pt_add(P,Q,A)]=i,j
    assert len(grid)==p*p
    def mat(f):
        a,c=grid[f(U)]
        b,d=grid[f(V)]
        return (a,b,c,d)
    return U,V,int(ep),mat
def velu(K,R,A,B,n):
    x=R.gen()
    f=x**3+A*x+B
    if n==2:
        roots=f.roots()
        assert len(roots)==3
        cand=[(a,)for a,m in roots]
    elif n==5:
        d3=3*x**4+6*A*x**2+12*B*x-A*A
        d4=x**6+5*A*x**4+20*B*x**3-5*A*A*x**2-4*A*B*x-8*B**2-A**3
        d5=32*f*f*d4-d3**3
        roots={a for a,m in d5.roots()}
        assert len(roots)==12
        cand=[]
        while roots:
            a=roots.pop()
            b=(3*a**2+A)**2/(4*f(a))-2*a
            assert a!=b and b in roots and (3*b**2+A)**2/(4*f(b))-2*b==a
            roots.remove(b);cand.append((a,b))
    else:raise ValueError
    vals=[]
    for H in cand:
        m=1 if n==2 else 2
        C=[(a,m*(3*a*a+A),2*m*f(a))for a in H]
        A1=A-5*sum(t for _,t,_ in C)
        B1=B-7*sum(w+a*t for a,t,w in C)
        if A1==n*n*A and B1==-n**3*B:vals.append(C)
    C,=vals
    d=K(-n).sqrt()
    def endo(P):
        a,b=P
        g=a;h=1
        for u,t,w in C:
            z=1/(a-u)
            g+=t*z+w*z*z
            h-=t*z*z+2*w*z**3
        X,Y=g/d**2,b*h/d**3
        assert Y**2==X**3+A*X+B
        return X,Y
    return endo,sorted([flat(u) for u,t,w in C]),flat(d)
def setup(D,seed=0):
    data,=read(wave/'divisors'/'packets.json')[str(D)]
    assert data['trace_square']==-2*q and D in (-8,-20)
    K=fq_default_ctx(q,4,'z',fq_type='FQ_NMOD')
    R=fq_default_poly_ctx(K)
    w=K(2).sqrt()
    assert w.frobenius()==-w
    j=K(data['j'][0])+w*data['j'][1]
    k=j/(j-1728)
    A,B=-3*k,-2*k
    U,V,ep,mat=split_torsion(K,A,B,20261222+seed-D)
    h=-D//4
    endo,roots,d=velu(K,R,A,B,h)
    L=mat(endo)
    assert tr(L)==0 and det(L)==h and sq(L)==(-h%p,0,0,-h%p)
    marks=dict(Y=[],O=[])
    for a in range(p):
        for b in range(1,p):
            c=(5-a*a)*pow(b,-1,p)%p
            J=(a,b,c,-a%p)
            if normJ(J)!=J:continue
            assert sq(J)==(5,0,0,5)
            if mm(J,L)==mm(L,J):marks['Y'].append(J)
            if mm(J,L)==neg(mm(L,J)):marks['O'].append(J)
    assert len(marks['Y'])==int(data['inner']) and len(marks['O'])==data['outer_per_j']
    F=None
    if D==-8:
        F=mat(lambda P:tuple(x.frobenius()for x in P))
        assert det(F)==1 and sq(F)==neg(I)
        assert mm(L,F)==neg(mm(F,L))
        assert all((A:=normJ(mm(mm(F,J),inv2(F)))) in marks['O'] and A!=J for J in marks['O'])
    info=dict(D=D,j=data['j'],lift=data['lift'],modulus=str(K.modulus()),iota=flat(w),U=list(map(flat,U)),V=list(map(flat,V)),pair=ep,kernel_x=roots,d=d,L=L,F=F,marks=marks)
    return K,R,j,w,U,V,ep,info
if __name__=='__main__':
    for D in (-8,-20):print(setup(D)[-1],flush=True)
