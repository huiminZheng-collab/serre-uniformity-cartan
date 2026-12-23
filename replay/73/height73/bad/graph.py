"""Regenerate geometric supersingular Hecke matrices by level-one modular functions.
Pure Python. Run inside height73/bad. All entries are exact integers.
"""
import math,json,itertools
from pathlib import Path
from functools import cache
from fractions import Fraction
p,q=73,293
source=Path('../source/level73/serre73_wave2')
ns=[m for m in range(2,230) if m%p and math.isqrt(m)**2!=m]
def sigma(n):return sum(d for d in range(1,n+1) if n%d==0)
def mm(A,B):return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)] for r in A]
def tr(A):return list(map(list,zip(*A)))
def sub(A,B,f=1):return [[x-f*y for x,y in zip(r,s)] for r,s in zip(A,B)]
def eye(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def solve(A,B,mod=0):
    n=len(A)
    M=[a+b for a,b in zip(A,B)]
    for i in range(n):
        k=next(k for k in range(i,n) if M[k][i])
        M[i],M[k]=M[k],M[i]
        w=M[i][i]
        M[i]=[x*pow(w,-1,mod)%mod if mod else Fraction(x,w) for x in M[i]]
        for k in range(n):
            if k!=i and M[k][i]:
                M[k]=[(a-M[k][i]*b)%mod if mod else a-M[k][i]*b for a,b in zip(M[k],M[i])]
    return [r[n:] for r in M]
def snc(l,weights,ordinary):
    # weights = Aut(E)/{1,-1} for each supersingular geometric invariant
    mult=[(l-1)//2];edges=[];F=[]
    def add(i,r):
        edges.append((i,len(mult)));mult.append(r)
        return len(mult)-1
    if ordinary:add(add(0,(l-1)//3),(l-1)//6)
    for w in weights:
        D=add(0,(l+1)//w)
        if w!=2:add(D,(l+1)//(2*w))
        F.append(add(D,1))
    r=len(mult)
    A=[[0]*r for i in range(r)]
    for i,j in edges:A[i][j]=A[j][i]=1
    for i,v in enumerate(mult):
        s=sum(a*b for a,b in zip(A[i],mult))
        assert s%v==0
        A[i][i]=-s//v
    assert mm(A,tr([mult]))==[[0]]*r
    B=[i for i in range(r) if i not in F]
    def bl(I,J):return [[A[i][j] for j in J] for i in I]
    L=solve(bl(B,B),bl(B,F))
    S=sub(bl(F,F),mm(bl(F,B),L))
    assert S==[[Fraction(12,w*weights[j])-(l-1)*int(i==j)/Fraction(w) for j in range(len(F))] for i,w in enumerate(weights)]
    for j,w in enumerate(weights):
        v=[Fraction(0)]*r
        v[F[j]]=Fraction(w,l-1)
        v[F[j]-1]=Fraction(2 if w==2 else 1,l-1)
        if w!=2:v[F[j]-2]=Fraction(2,l-1)
        a=mm(A,tr([v]))
        assert a[0][0]==Fraction(2,l-1) and a[F[j]][0]==-1 and sum(abs(x[0]) for x in a)==1+Fraction(2,l-1)
    print('level',l,'weights',weights,'multiplicity',mult,'edges',edges,'diagonal',[A[i][i] for i in range(r)],'Schur',[[str(x) for x in row] for row in S])
    return S
def jseries(k,P): # coefficients of t*j(t), inclusive k
    e=[1]+[0]*k;d=[1]+[0]*k
    for a in range(1,k+1):
        for i in range(a,k+1,a):e[i]=(e[i]+240*a**3)%P
        for i in [a*(3*a-1)//2,a*(3*a+1)//2]:
            if i<=k:d[i]=(-1)**a
    def mul(a,b):
        z=[0]*(k+1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b[:k+1-i]):z[i+j]+=x*y
        return [v%P for v in z]
    for _ in range(3):d=mul(d,d)
    d=mul(d,mul(d,d))
    a=mul(e,mul(e,e))
    for i in range(1,k+1):a[i]=(a[i]-sum(d[j]*a[i-j] for j in range(1,i+1)))%P
    assert a[:4]==[x%P for x in [1,744,196884,21493760]]
    return a
def mul(a,b):return ((a[0]*b[0]+5*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
def pol(a,x):
    y=(0,0)
    for b in a[::-1]:
        c,d=mul(y,x);y=((c+b)%p,d)
    return y
def hasse():
    # [X^72](X^3-3kX-2k)^36. Strip k^12 and clear (j-1728)^6.
    z=[0]*7
    for r in range(18,25):
        s=72-3*r;u=36-r-s
        w=math.comb(36,r)*math.comb(36-r,s)*(-3)**s*(-2)**u
        for j in range(r-17):z[24-r+j]=(z[24-r+j]+w*math.comb(r-18,j)*(-1728)**(r-18-j))%p
    assert z[-1] and pol(z,(0,0))!=(0,0) and pol(z,(1728%p,0))!=(0,0)
    roots=[x for b in range(p) for a in range(p) if pol(z,x:=(a,b))==(0,0)]
    print('Hasse monic ascending',[x*pow(z[-1],-1,p)%p for x in z],'roots in a+b sqrt(5)',roots)
    assert len(roots)==6 and pow(5,36,p)==72
    return roots
def faber(J,x):
    # -t*d log(t*j(t)-t*x)/dt
    u,v=x
    A=[0];B=[0]
    R=J[:];R[1]=(R[1]-u)%p
    for n in range(1,len(J)):
        a=-n*R[n]+5*v*B[-1]-sum(i*j for i,j in zip(R[1:n],A[:0:-1]))
        b=int(n==1)*v+v*A[-1]-sum(i*j for i,j in zip(R[1:n],B[:0:-1]))
        A.append(a%p);B.append(b%p)
    return list(zip(A,B))
def matrices(ss):
    J=jseries(5*q,p)
    G=[faber(J,x) for x in ss]
    def rows(m):
        M=[[sigma(m)%p]*6]
        for r in range(1,6):
            for h in (0,1):
                M.append([sum(d*g[r*m//d**2][h] for d in range(1,r+1) if m%d==r%d==0)%p for g in G])
        return M
    V=rows(1)
    for ix in itertools.combinations(range(11),6):
        try:L=solve([V[i] for i in ix],eye(6),p)
        except StopIteration:continue
        break
    print('Faber rows',ix)
    out={}
    @cache
    def exact(t):
        if t in out:return out[t]
        l=next(l for l in range(2,t) if t%l==0)
        Z=mm(out[l],exact(t//l))
        return Z if t%(l*l) else sub(Z,exact(t//l//l),l)
    for m in [1]+ns+[q]:
        U=rows(m)
        S=[[x%p for x in a] for a in mm(L,[U[i] for i in ix])]
        if any(sum(row)!=sigma(m) for row in S):
            print('modular counts wrap at',m)
            T=exact(m)
            assert S==[[u%p for u in a] for a in T]
            S=T
        assert S==tr(S) and all(sum(a)==sigma(m) for a in S),(m,S)
        assert [[x%p for x in a] for a in mm(V,S)]==U
        out[m]=S
    return out
def cvector(ss):
    # CM polynomials accepted for this step, verified separately
    H={43:[884736000,1],31:[1566028350940383,-58682638134,39491307,1],83:[549755813888000000000,-41490055168000000,2691907584000,1]}
    c={k:[int(pol(f,x)==(0,0)) for x in ss] for k,f in H.items()}
    assert all(sum(c[k])==len(H[k])-1 for k in c)
    return c
def main():
    S=snc(p,[1]*6,True)
    snc(79,[1]*6+[2],True)
    snc(83,[1]*6+[2,3],False)
    ss=hasse();M=matrices(ss);c=cvector(ss)
    d={k:[294*u-v for u,v in zip(a,mm([a],M[q])[0])] for k,a in c.items()}
    assert all(sum(a)==0 and mm([a],S)==[[-72*u for u in a]] for a in d.values())
    print('CM',c,'d',d,'S293',M[q])
    f=(pow(p,q-1,q*q)-1)//q
    assert f==138 and f*pow(72,-1,q)%q==124
    tab=[]
    for a,b in itertools.combinations(c,2):
        for n in ns:
            A=mm(mm([d[a]],M[n]),tr([d[b]]))[0][0]
            C=mm(mm([c[a]],M[n]),tr([c[b]]))[0][0]
            tab.append([a,b,n,C,A,A*124%q])
    Path('vertical.tsv').write_text('a\tb\tm\tcollisions\tproduct\tcorrection\n'+''.join('\t'.join(map(str,r))+'\n' for r in tab))
    print('nonzero vertical',sum(bool(x[-1]) for x in tab),'first',tab[0])
    Path('graphs.json').write_text(json.dumps(dict(ss=ss,c=c,d=d,M=M)))
    lines=(source/'height/brandt.out').read_text().splitlines()
    B={n:z for n,z in (json.loads(l[7:]) for l in lines if l.startswith('BRANDT='))}
    @cache
    def repo(n):
        if n==1:return eye(6)
        if n in B:return B[n]
        l=next(l for l in B if n%l==0)
        z=mm(B[l],repo(n//l))
        return z if n%(l*l) else sub(z,repo(n//l//l),l)
    assert all(repo(n)==z for n,z in M.items())
    print('independent matrices equal to repository recursion',len(M),'including identity')
if __name__=='__main__':main()
