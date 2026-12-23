"""Identify the full supersingular support over F_293[i], i^2=2.
The four centres use the raw descent, the other five fibres use low-degree rational maps.
"""
import numpy as np,json,sys
from pathlib import Path
from random import Random
from collections import Counter
sys.path.insert(0,str(Path('jets').resolve()))
from maps import K,der,gcd,plus,neg,mul
assert __debug__
q=293;p=73
rng=Random(739)
root=Path('evidence/source/level73')
a,b,c=[root/f'serre73_wave{i}' for i in range(1,4)]
def read(f):return json.loads(f.read_bytes())
ch=np.array(read(b/'curve/chosen.json'))
M=read(b/'curve/tangents.json')
maps=read(Path('jets/maps.json'))
Z={pow(16,i,q):i for i in range(p)}
roots={K(i,j)**2:K(i,j) for i in range(q) for j in range(q)}
iota=K(0,1)
assert len(roots)==(q*q+1)//2 and iota not in roots
def frame(j):
    k=j/(j-1728)
    A=-3*k*iota**2;B=-2*k*iota**3
    def add(X,Y,want=False):
        if X is None:return Y
        if Y is None:return X
        x,y=X;u,v=Y
        if x==u and y==-v:return None
        m=(3*x*x+A)/(2*y) if x==u else (y-v)/(x-u)
        r=m*m-x-u
        h=r,m*(x-r)-y
        return (h,m) if want else h
    def pick():
        while True:
            x=K(rng.randrange(q),rng.randrange(q))
            f=x**3+A*x+B
            if f in roots:
                U=add((x,roots[f]),(x,roots[f]));V=add(U,U)
                if V is not None:return V
    def multiples(P):
        v=[None,P];s=[None,K(0)]
        for h in range(2,p):
            R,m=add(P,v[-1],True)
            v.append(R);s.append(s[-1]+m)
        assert add(v[-1],P) is None
        e=-(s[36]+s[37])/73
        w=[None]+[s[i]+i*e for i in range(1,p)]
        assert all(w[i]==-w[-i] for i in range(1,p))
        return v,w
    U,E=multiples(pick());X=pick()
    while X in U:X=pick()
    V,H=multiples(X)
    def miller(T,Y):
        x,y=T[1];u,v=Y;f=K(1)
        for h in range(1,p-1):
            R,m=add(T[h],T[1],True)
            f=f*(v-y-m*(u-x))/(u-R[0])
        return f*(u-x)
    ep=-miller(U,V[1])/miller(V,U[1])
    assert ep.imag==0 and int(ep.real) in Z and ep!=1
    e=Z[int(ep.real)]
    labels={};slope=np.zeros((p,p,2),dtype='i8');symbol=np.zeros((p,p),dtype='i8')
    for i in range(73):
        for h in range(73):
            if not(i or h):continue
            if i*h:
                R,m=add(U[i],V[h],True)
                z=E[i]+H[h]+m
            else:R,z=(U[i],E[i]) if i else (V[h],H[h])
            labels[R]=i,h
            slope[i,h]=z.out()
            x,y=R
            div=3*x**4+6*A*x*x+12*B*x-A*A
            norm=int(div.real*div.real-2*div.imag*div.imag)%q
            symbol[i,h]=Z[pow(norm,4,q)] # local log of the relative norm
    assert len(labels)==5328
    return A,B,U[1],V[1],labels,e,slope,symbol
def axis(w,A,B,U,V,labels):
    mu=K(*w['mu']);t=w['D']%2;n=(t*t-w['D'])//4
    assert mu**2-t*mu+n==0 and 4*n<293
    f,g=[[K(*j) for j in w[key]] for key in ('f','g')]
    assert len(gcd(f,g))==1 and len(f)==n+1 and len(g)==n
    h=plus(mul(der(f),g),neg(mul(f,der(g))))
    assert not plus(mul([B,A,K(),K(1)],h,h),neg(mul([mu*mu],g,plus(mul(f,f,f),mul([A],f,g,g),mul([B],g,g,g)))))
    def ev(a,x):
        z=K()
        for v in reversed(a):z=z*x+v
        return z
    def act(P):
        x,y=P
        return labels[ev(f,x)/ev(g,x),y*ev(h,x)/(mu*ev(g,x)**2)]
    L=np.array([act(U),act(V)]).T
    assert L.trace()%73==t and (L[0,0]*L[1,1]-L[0,1]*L[1,0])%p==n
    return (2*L-t*np.eye(2,dtype='i8'))%p
def allmarks():
    for x in range(73):
        for y in range(1,37):
            yield np.array([[x,y],[(5-x*x)*pow(y,-1,p),-x]])%p
r,s=np.indices((p,p)).reshape(2,-1)[:,1:]
def coord(J,ep,S):
    u,v=J@np.stack((r,s))%p
    m=(r*v-s*u)%p
    m=np.minimum(m,p-m)
    assert (np.bincount(m)[1:]==148).all()
    z=np.array([pow(16,ep*i%p,q) for i in range(p)])
    W=S[r,s]
    out=np.empty((228,2),dtype='i8')
    for b in set(ch[:,0]):
        idx=ch[:,0]==b
        T=S[(b*r+u)%p,(b*s+v)%p]+S[(b*r-u)%p,(b*s-v)%p]
        val=np.column_stack((T[:,0]*W[:,0]+2*T[:,1]*W[:,1],T[:,0]*W[:,1]+T[:,1]*W[:,0]))%q
        H=np.zeros((37,2),dtype='i8')
        np.add.at(H,m,val)
        a=ch[idx,1,None]*np.arange(37)
        out[idx]=(z[a%p]+z[-a%p])@H%q
    w=K(*out[0])
    assert w
    return tuple(tuple((K(*v)/w).out()) for v in out)
def normpt(P):
    w=K(*P[0]);return tuple(tuple((K(*v)/w).out()) for v in P)
def check_packets():
    for w in maps:
        d=w['D'];j=w['j']
        A,B,U,V,L,e,S,R=frame(K(*j));H=axis(w,A,B,U,V,L)
        found=set()
        for J in allmarks():
            if not ((J@H-H@J)%73).any():ty='Y'
            elif not ((J@H+H@J)%73).any() and d!=-51:ty='O'
            else:continue
            found.add((ty,coord(J,e,S)))
        if d in (-8,-20):src=[(t['type'],normpt(t['P'])) for t in read(c/f'packet25/coords{-d}.json')['rows']]
        else:src=[(t['kind'],normpt(t['coord'])) for t in read(c/'packet13/coords13.json') if t['j']==j]
        assert len(src)==len(found)=={-8:36,-20:38,-51:1,-52:38}[d] and found==set(src),(d,j,Counter(t for t,P in found),len(found^set(src)))
        print(d,j,'CM axis',H.ravel().tolist(),'pairing exponent',e,Counter(t for t,P in found),flush=True)
def centres():
    R=[line.split()[1:] for line in Path('evidence/tables.txt').read_text().splitlines() if line.startswith('293 ')]
    for d,row in [('-7',193),('-11',243),('-28',125),('-163',91)]:
        j,*xs=map(int,R[row-1]);assert j==M[d]['j']
        A,B,U,V,L,e,S,F=frame(K(j))
        # Frobenius over F_q on the untwisted model, transported through the twist.
        scale=iota**146
        def fr(P):
            x,y=P
            x=K(x.real,-x.imag)/scale**2
            y=K(y.real,-y.imag)/scale**3
            return L[x,y]
        H=np.array([fr(U),fr(V)]).T
        assert not ((H@H+np.eye(2,dtype='i8'))%p).any()
        count=0;hit=0
        for J in allmarks():
            if ((H@J+J@H)%p).any():continue
            count+=1
            u,v=J@np.stack((r,s))%p
            a=e*(r*v-s*u)%p
            y=a*a%p;t=y.copy();R0=[]
            for k in range(2,36,2):
                R0.append(int(t@F[r,s]*37%p)) # divide norm by extension degree two
                t=t*y%p
            if R0!=xs:continue
            hit+=1
            assert coord(J,e,S)==normpt([[v,0] for v in M[d]['point']])
            print(d,'j',j,'row',row,'matrix',J.ravel().tolist(),'Weil exponent',e,'all coords verified',flush=True)
        assert count==36 and hit==1
centres()
check_packets()
print('PASS')

