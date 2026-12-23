"""New 73-level full-table check using psi_5, quadratic twists, and the 1,2,4,8,9,18,36,72,73 pairing chain.
Input: none in generating data. After construction compare to psi_3 on all 17 channels.
python -B alt5.py 293   (or 439, or no argument to run both).
"""
from collections import Counter
from flint import fq_default_ctx
from math import gcd
from pathlib import Path
from random import Random
from time import monotonic
import sys
if not __debug__:raise RuntimeError("assertions required")
here=Path(__file__).resolve().parent
p=73
K=tuple(range(2,36,2))
def factor(m,k):return (pow(m,-2*k,p)-m*m)%p
def normals(t):
    # F(P)=Q, F(Q)=tQ-P. In the nonsplit case use A=r(F-t/2) directly.
    # When t=0, A anticommutes with F, choose one sign of the first coefficient.
    if t%p:
        return [(r,t*r,r) for r in range(1,37) if (r*r*(t*t-4)-20)%p==0]
    return [(r,2*b,-r) for r in range(1,37) for b in range(p) if (r*r+b*b-5)%p==0]
def enumerate_curve(q,A,B,t,F,h,logz,rng):
    a,b=F(A),F(B)
    def step(U,V):
        if U is None:return V,None
        if V is None:return U,None
        x,y=U;xx,yy=V
        if x==xx and y+yy==0:return None,None
        slope=(3*x*x+a)/(2*y) if x==xx else (y-yy)/(x-xx)
        new=slope*slope-x-xx
        return (new,slope*(x-new)-y),slope
    def times(U,n):
        out=None
        while n:
            if n%2:out=step(out,U)[0]
            U=step(U,U)[0];n//=2
        return out
    def pairing_fn(U,V):
        f=F.one();R=U
        for i in (2,4,8,9,18,36,72,73):
            if i%2: S=U
            else: S=R;f=f*f
            W,s=step(R,S)
            if W is None:
                assert i==p
                f=f*(V[0]-R[0])
            else:
                f=f*(V[1]-R[1]-s*(V[0]-R[0]))/(V[0]-W[0])
            R=W
        assert R is None and f!=0
        return f
    s0,s1=2,t
    for i in range(h):s0,s1=s1,t*s1-q*s0
    co,r=divmod(q**h+1-s0,p*p)
    assert r==0 and co%p
    for trial in range(100):
        x=F([rng.randrange(q) for i in range(h)])
        sq=x**3+a*x+b
        if not sq.is_square():continue
        P=times((x,sq.sqrt()),co)
        if not P:continue
        Q=tuple(v**q for v in P)
        assert times(P,p) is None
        if t%p==0 and (Q==times(P,27) or Q==times(P,46)):continue
        assert step(P,tuple(v**q for v in Q))[0]==times(Q,t%p)
        break
    else:raise ValueError('torsion')
    eps=-pairing_fn(P,Q)/pairing_fn(Q,P)
    e=logz[int(eps)]
    assert e
    def half(T):
        out=[None,T]
        for i in range(2,37):out.append(step(out[-1],T)[0])
        return out+[(x,-y) for x,y in reversed(out[1:])]
    X,Y=half(P),half(Q)
    # Group by Frobenius AND negation. psi5 is even.
    seen={(0,0)}
    data=[]
    for i in range(37):
        for j in range(73):
            if (i,j) in seen:continue
            r,s=i,j
            old=len(seen)
            for k in range(h):
                seen.update(((r,s),(-r%p,-s%p)))
                r,s=-s%p,(r+t*s)%p
            assert (r,s)==(i,j)
            mult,rem=divmod(len(seen)-old,h)
            assert not rem and mult in (1,2)
            x,y=step(X[i],Y[j])[0]
            sq=y*y;u=x*x;v=a*a
            g3=3*u*u+6*a*u+12*b*x-v
            g4=u*u*u+5*a*u*u+20*b*u*x-5*v*u-4*a*b*x-8*b*b-v*a
            value=32*sq*sq*g4-g3**3
            assert value
            z=pow(int(value.norm()),(q-1)//p,q)
            data.append((i*i,i*j,j*j,mult*logz[z]))
    assert len(seen)==p*p
    rows=[]
    for A,B,C in normals(t):
        # Check Q(-Y,X+tY) = sign Q(X,Y) as polynomials.
        sign=1 if t%p else -1
        assert (B*B-4*A*C-20)%p==0
        assert all(v%p==0 for v in (C-sign*A,2*C*t-B-sign*B,A-t*B+C*t*t-sign*C))
        mass=[0]*p
        for u,v,w,l in data:mass[(e*(A*u+B*v+C*w))%p]+=l
        rows.append(tuple(sum(mass[m]*pow(m,k,p) for m in range(1,p))%p for k in K))
    return rows

def table(q):
    start=monotonic()
    z={293:16,439:2}[q]
    gen=next(x for x in range(2,q) if len({pow(x,i,q) for i in range(q-1)})==q-1)
    logz={pow(z,i,q):i for i in range(p)}
    rng=Random(2026122200+q)
    eta=[0]+[logz[pow(1-pow(z,i,q),(q-1)//p,q)] for i in range(1,p)]
    rows=set()
    for u in range(1,37):
        val=tuple(sum((eta[5*i%p]-25*eta[i])*pow(-5*i*i*pow(u,-1,p),k,p) for i in range(1,p))%p for k in K)
        rows.add(('c'+str(u),val))
    assert len(rows)==36
    contexts={};stats=Counter()
    squares=Counter((x*x)%q for x in range(q))
    for j in range(q):
        if j==0:models=[(0,pow(gen,i,q)) for i in range(gcd(6,q-1))]
        elif j==1728%q:models=[(pow(gen,i,q),0) for i in range(gcd(4,q-1))]
        else:
            # Relative to the model (3j/(1728-j),2j/(1728-j)), always take a nonsquare twist.
            u=gen*pow(1728-j,2,q)%q
            c=j*pow(1728-j,-1,q)%q
            models=[(3*c*u**2%q,2*c*u**3%q)]
        distinct=set();count=0
        for A,B in models:
            assert (1728*4*A**3-j*(4*A**3+27*B**2))%q==0
            t=q-sum(squares[(x**3+A*x+B)%q] for x in range(q))
            n=len(normals(t))
            assert n==(36 if not t else int(pow(t*t-4,36,p)==72))
            if not n:continue
            count+=n
            r,s=1,0
            for h in range(1,75):
                r,s=-s%p,(r+t*s)%p
                if (r,s)==(1,0):break
            assert h in (4,37,74)
            if h not in contexts:contexts[h]=fq_default_ctx(q,h,'w',fq_type='FQ_NMOD')
            distinct.update(enumerate_curve(q,A,B,t,contexts[h],h,logz,rng))
        assert len(distinct)*len(models)==count
        stats[len(distinct)]+=1
        rows.update((str(j),v) for v in distinct)
        if j%100==0: print(q,'through j',j,len(rows),round(monotonic()-start,2),flush=True)
    assert len(rows)=={293:472,439:784}[q]==len(set(v for j,v in rows))
    orig=set()
    for line in (here.parent.parent/'serre73_wave1'/f'table{q}.txt').read_text().splitlines():
        j,*v=line.split()
        orig.add((j,tuple(int(x)*factor(5,k)*pow(factor(3,k),-1,p)%p for k,x in zip(K,v,strict=True))))
    assert rows==orig,(len(rows-orig),next(iter(rows-orig),None))
    (here/f'psi5_{q}.txt').write_text(''.join(j+' '+' '.join(map(str,v))+'\n' for j,v in sorted(rows,key=lambda r:r[1])),encoding='ascii')
    print(q,'PASS psi5',len(rows),'rows',len(rows)*17,'values',sorted(stats.items()),round(monotonic()-start,2),flush=True)
if __name__=='__main__':
    for q in list(map(int,sys.argv[1:])) or [293,439]:table(q)
