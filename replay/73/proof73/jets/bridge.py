"""Identify modular-symbol and geometric coordinates, then reconstruct H and Q from the independently traced logs."""
from chart import *
f=np.load('cusps.npy')
def cusp(a):
    a=a%p
    return f[min(a,p-a)-1]
def regular(A):return A.reshape(-1,d)@B%q
U=regular(f[:,1:8,:])
_,piv=reduce(U.T,g+59)
assert len(piv)==g
Z,ix=reduce(np.hstack([U[piv],np.eye(g,dtype=np.int64)]),g)
inv=Z[:,g:]
def geometric(l):
    rows=[cusp(a*pow(l,-1,p))[k*l]+(l*cusp(a*l)[k//l] if k%l==0 else 0) for a in range(1,37) for k in range(1,8)]
    V=regular(np.stack(rows))
    T=inv@V[piv]%q
    assert np.array_equal(U@T%q,V)
    return T
T={l:geometric(l) for l in (2,3,5,13)}
for l in (2,3,5):assert np.array_equal(T[l],mat(C/f'T{l}.json'))
T[q]=mat(C/'T293.json')
id0=np.eye(g,dtype=np.int64)
R=one/'rank'
P=np.array([int(r)%q for r in read(R/'integral73.json')['P']])
V=read(R/'span73.json')['T']
V[str(q)]=read(R/'aux73.json')[str(q)]['reduced']
Y=[id0[0]]
for i in range(g):Y.append(Y[-1]@T[5]%q)
Y=np.stack(Y)
note('Krylov det',det(Y[:-1]))
assert not np.any(P@Y%q)
for l,M in T.items():
    u=V[str(l)]
    assert np.array_equal(np.array(u)@Y[:len(u)]%q,M[0])
    assert not np.any((T[5]@M-M@T[5])%q)
    note('Hecke match',l,'trace',M.trace()%q)
T[20]=(T[2]@T[2]-3*id0)%q@T[5]%q
A=T[2]-id0
v=np.load('traced.npz')
s={int(k[1:]):v[k] for k in v.files if k[0]=='v'}
for D,t in read(two/'logs/sums.json').items():assert np.array_equal(s[int(D)],t)
assert np.array_equal(s[-80],s[-20]@A%q)
assert np.array_equal(s[-44],s[-11]@T[2]%q)
assert np.array_equal(s[-28],s[-7]@(A-id0)%q)
F={2:2*s[-7]+s[-8],5:2*s[-11]+s[-20],13:s[-52]+2*s[-51]+2*s[-43],20:s[-80]+2*s[-44]+2*s[-31]}
beta=mat(two/'height/beta.json')
Z,I=reduce(np.hstack([id0-T[q],id0]),g)
assert len(I)==g
W=Z[:,g:]
for D,b in read(three/'fixed/five.json').items():
    y=s[int(D)];e=v['e'+D];h=e@beta%q
    Q=[];H=[]
    for n in b['indices']:
        Q.append(int(h@(e@T[n])%q))
        H.append(int((F[n]-2*y@T[n])@W@h%q))
    assert Q==b['Q'] and H==b['H']
    note('D',D,'H',H,'Q',Q)
note('PASS')
