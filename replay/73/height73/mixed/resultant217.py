"""Direct modular-polynomial check of H73(217). Pure Python. 
Input CM polynomials are taken from wave1/loops.out. No norm-count or Brandt input."""
from itertools import permutations
from math import prod
p=73;prec=128;M=p**prec
assert __debug__
def add(a,b,z=1):
    return [((a[i] if i<len(a) else 0)+z*(b[i] if i<len(b) else 0))%M for i in range(max(len(a),len(b)))]
def mul(a,b,n=10**9):
    if not a or not b:return []
    a=a[:n];b=b[:n];n=min(n,len(a)+len(b)-1)
    if min(len(a),len(b))<=100:
        return [sum(a[k]*b[i-k] for k in range(max(0,i+1-len(b)),min(len(a),i+1)))%M for i in range(n)]
    # positive Kronecker substitution, with no carries from one coefficient to another
    w=((M*M*min(len(a),len(b))).bit_length()+7)//8
    def pack(t):return int.from_bytes(b''.join((int(x)%M).to_bytes(w,'little') for x in t),'little')
    h=(pack(a)*pack(b)).to_bytes(w*(len(a)+len(b)-1),'little')
    return [int.from_bytes(h[i*w:(i+1)*w],'little')%M for i in range(n)]
def t_times_j(n):
    def eis(a,z):
        u=[1]+[0]*n
        for k in range(1,n+1):
            for i in range(k,n+1,k):u[i]+=z*(k**a)
        return [x%M for x in u]
    a=eis(3,240);b=eis(5,-504)
    u=mul(a,mul(a,a,n+1),n+1)
    delta=add(u,mul(b,b,n+1),-1)
    delta=[x*pow(1728,-1,M)%M for x in delta[1:]];assert delta[0]==1
    inv=[1]
    while len(inv)<n:
        m=min(n,2*len(inv))
        inv=mul(inv,add([2],mul(inv,delta,m),-1),m)
    assert mul(delta,inv,n)==[1]+[0]*(n-1)
    v=mul(u,inv,n)
    assert v[:4]==[1,744,196884,21493760]
    return v
def phi(l):
    N=l*l+l+2;f=t_times_j(N)
    powers=[[1]+[0]*(l+1)];ps=[None];a=[1]
    for k in range(1,l+2):
        a=mul(a,f,N)
        powers.append(a[:l+2])
        if k<=l:ps.append([l*a[l*i+k]%M for i in range(l+1)])
    c=[[1]+[0]*l]
    for k in range(1,l+1):
        v=[]
        for i in range(1,k+1):v=add(v,mul(ps[i],c[k-i],l+1))
        c.append([(-x*pow(k,-1,M))%M for x in v])
    # c_l also has -t^-1, since its only negative contribution is from ps[l].
    def read(k,i):
        if k<0 or k>l:return 0
        if i<0:return -int(i==-1 and k==l)
        return c[k][i]
    rows=[]
    for k in range(l+2):
        g=[(read(k,-i)-read(k-1,l-i)-744*read(k-1,-i))%M for i in range(l+2)]
        b=[0]*(l+2)
        for j in range(l+1,-1,-1):
            b[j]=g[j]
            for i in range(j+1):g[i]=(g[i]-b[j]*powers[j][j-i])%M
        rows.append(b)
    rows.reverse()
    assert all(rows[i][j]==rows[j][i] for i in range(l+2) for j in range(l+2))
    assert rows[l+1][0]==1 and rows[l][l]==M-1
    return rows
def rem(a,b,m):
    a=[v%m for v in a];assert b[-1]==1
    while len(a)>=len(b):
        u=a[-1]
        for i in range(1,len(b)+1):a[-i]=(a[-i]-u*b[-i])%m
        assert a.pop()==0
    return a+[0]*(len(b)-1-len(a))
def sign(s):return (-1)**sum(x>y for i,x in enumerate(s) for y in s[i+1:])
def norm(phi,h):
    r=len(h)-1
    mat=[list(zip(*(rem([0]*i+row,h,M) for row in phi))) for i in range(r)]
    out=[]
    for s in permutations(range(r)):
        a=[1]
        for j in range(r):a=mul(a,mat[j][s[j]])
        out=add(out,a,sign(s))
    assert out[-1]==1
    return out
def ord_factor(a,b):
    a=[x%p for x in a];e=0
    while len(a)>=len(b) and not any(rem(a,b,p)):
        q=[]
        while len(a)>=len(b):
            u=a[-1];q.append(u)
            for i in range(1,len(b)+1):a[-i]=(a[-i]-u*b[-i])%p
            a.pop()
        assert not any(a);a=q[::-1];e+=1
    return e
A=norm(phi(7),[884736000,1])
B=norm(phi(31),[549755813888000000000,-41490055168000000,2691907584000,1])
print('degrees',len(A)-1,len(B)-1)
# Obtain each irreducible factor of A mod p by trial division through quadratics.
fac=[]
for b in [[i,1] for i in range(p)]+[[i,j,1] for i in range(p) for j in range(p) if pow((j*j-4*i)%p,(p-1)//2,p)==p-1]:
    e=ord_factor(A,b)
    if e:fac.append((b,e,ord_factor(B,b)))
assert sum((len(b)-1)*e for b,e,f in fac)==8
K=sum((len(b)-1)*e*f for b,e,f in fac)
print('common factor data (factor in ascending order, first mult, second mult)',fac)
mat=[rem([0]*i+B,A,M) for i in range(8)]
r=sum(sign(s)*prod(mat[i][s[i]] for i in range(8)) for s in permutations(range(8)))%M
assert r
v=0
while r%p==0:r//=p;v+=1
print('precision',prec,'valuation',v,'unit mod p',r%p,'matching pairs',K,'H73',v-K)
assert (v,K,v-K)==(127,126,1)
