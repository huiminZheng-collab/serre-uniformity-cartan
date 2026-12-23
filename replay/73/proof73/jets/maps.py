"""Solve the differential equation at infinity over F_293[i], i^2=2."""
import json
if not __debug__:raise RuntimeError()
q=293
class K(complex):
    def __new__(cls,x=0,y=0):
        a=complex(x,y)
        assert a.real.is_integer() and a.imag.is_integer() and max(abs(a.real),abs(a.imag))<2**48
        return complex.__new__(cls,int(a.real)%q,int(a.imag)%q)
    def __add__(s,t):return K(complex(s)+complex(t))
    __radd__=__add__
    def __neg__(s):return K(-complex(s))
    def __sub__(s,t):return s+(-t)
    def __rsub__(s,t):return (-s)+t
    def __mul__(s,t):
        t=K(t)
        return K(s.real*t.real+2*s.imag*t.imag,s.real*t.imag+s.imag*t.real)
    __rmul__=__mul__
    def __truediv__(s,t):
        t=K(t)
        return s*K(t.real,-t.imag)*pow(int(t.real*t.real-2*t.imag*t.imag),-1,q)
    def __rtruediv__(s,t):return K(t)/s
    def __pow__(s,n):
        assert n>=0
        t=K(1)
        for i in range(n):t=t*s
        return t
    def out(s):return [int(s.real),int(s.imag)]
def plus(*args):
    z=[K() for _ in range(max(map(len,args)))]
    for a in args:
        for k,b in enumerate(a):z[k]+=b
    while z and not z[-1]:z.pop()
    return z
def mul(a,*args):
    for b in args:
        v=[K() for _ in range(len(a)+len(b)-1)]
        for i,x in enumerate(a):
            for j,y in enumerate(b):v[i+j]+=x*y
        a=v
    return a
def neg(a):return [-x for x in a]
def der(a):return [i*a[i] for i in range(1,len(a))]
def coeff(a,i):return a[i] if 0<=i<len(a) else K()
def gcd(a,b):
    while b:
        while len(a)>=len(b):a=plus(a,mul([K()]*(len(a)-len(b))+[-a[-1]/b[-1]],b))
        a,b=b,a
    return a
def solve(D,j):
    invariant=j
    t=D%2;n=(t*t-D)//4
    iota=K(0,1)
    k=K(*j)/(K(*j)-1728)
    A=-3*k*iota**2;B=-2*k*iota**3
    h=next(K(0,i) for i in range(1,q) if 2*i*i%q==D%q)
    mu=(t+h)/2
    assert mu*mu-t*mu+n==0
    c=mu*mu
    r=[1/c]
    for l in range(1,2*n):
        v=[(1-i)*x for i,x in enumerate(r)]
        w=mul(v,v)
        dif=coeff(w,l)+A*coeff(w,l-2)+B*coeff(w,l-3)-c*(coeff(mul(r,r,r),l)+A*coeff(r,l-2)+B*(l==3))
        r.append(dif*c/K(2*l+1))
    M=[[r[i-j] for j in range(1,n)]+[-r[i]] for i in range(n+1,2*n)]
    for i in range(n-1):
        j=next(j for j in range(i,n-1) if M[j][i])
        M[i],M[j]=M[j],M[i]
        M[i]=[x/M[i][i] for x in M[i]]
        for j in range(n-1):
            if i!=j:M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i])]
    g=[K(1)]+[row[-1] for row in M]
    f=mul(g,r)
    assert not any(f[n+1:2*n])
    f=f[:n+1][::-1];g=g[::-1]
    assert len(gcd(f,g))==1
    H=plus(mul(der(f),g),neg(mul(f,der(g))))
    assert plus(mul([B,A,K(),K(1)],H,H),neg(mul([c],g,plus(mul(f,f,f),mul([A],f,g,g),mul([B],g,g,g)))))==[]
    print(D,invariant,n,mu.out(),flush=True)
    return dict(D=D,j=invariant,mu=mu.out(),f=[x.out() for x in f],g=[x.out() for x in g])
if __name__=='__main__':
    out=[solve(D,j) for D,j in [(-8,[89,0]),(-20,[292,1]),(-51,[212,0]),(-51,[243,0]),(-52,[233,34])]]
    with open('maps.json','w') as f:json.dump(out,f)
    print('PASS')
