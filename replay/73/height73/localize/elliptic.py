"""Check the elliptic-invariant multiplicities in the coarse j map."""
from collections import Counter
if not __debug__:raise RuntimeError('assertions required')
def audit(p,j):
    a,b,t,d=(0,1,-1,3) if j==0 else (1,0,0,2)
    ss=sum(pow(x**3+a*x+b,(p-1)//2,p) for x in range(p))%p==0
    assert ss==(p%d!=1 if d==3 else p%4!=1)
    if not ss:
        print('ordinary, excluded',p,j);return
    nu=next(v for v in range(2,p) if pow(v,(p-1)//2,p)==p-1)
    # Q(x,y)=u*x^2+v*x*y+w*y^2. Substitute A(x,y)=(-y,x+t*y).
    def norm(u,v,w):
        r=(u%p,v%p,w%p)
        return min(r,tuple((-x)%p for x in r))
    def act(R):
        u,v,w=R
        return norm(w,-v+2*w*t,u-v*t+w*t*t)
    forms={norm(u,v,(v*v-4*nu)*pow(4*u,-1,p)) for u in range(1,p) for v in range(p)}
    degree=p*(p-1)//2
    assert len(forms)==degree
    count=Counter()
    while forms:
        R=next(iter(forms))
        V=R;size=0
        while True:
            forms.remove(V);size+=1;V=act(V)
            if V==R:break
        assert d%size==0
        count[size]+=1
    actual=sum(n*m for n,m in count.items())
    printed=sum(d//n*m for n,m in count.items())
    assert actual==degree and printed!=degree
    print('supersingular',p,j,'length:count',dict(sorted(count.items())),'degree',actual,'printed',printed)
for p in (13,17,19,73,79,83):
    for j in (0,1728):audit(p,j)
