"""Final assembly from newly traced jets, recovered beta and verified residues.
Archive five.json is first opened after construction and solution of all five systems.
"""
from differentials import *
from math import gcd
from itertools import product
import functools
assert __debug__
G=193;I=np.eye(G,dtype='i8')
T={i:V(read(b/f'curve/T{i}.json')) for i in (2,5,293)}
A=T[5]
def orbit(x):
    r=[x]
    for i in range(G-1):r.append(r[-1]@A%q)
    return V(r)
K=orbit(I[0])
S=read(a/'rank/span73.json')['T']
def operator(m):return solve(K,orbit(V(S[str(m)])@K%q))
T[13]=operator(13)
T[20]=(T[2]@T[2]-3*I)%q@A%q
assert np.array_equal(T[20],(operator(20)-A)%q)
for n in (2,5,293):assert np.array_equal(operator(n),T[n])
V0=np.load('jets/traced.npz')
v={int(i[1:]):V0[i] for i in V0.files if i[0]=='v'}
for d,x in read(b/'logs/sums.json').items():assert np.array_equal(x,v[int(d)])
# Check that the rows defining the log sums are the same labelled points as the residues.
for d in (8,20):
    def rows(f):return sorted([r['P'] for r in read(c/f'packet25/{f}{d}.json')['rows']])
    assert rows('coords')==rows('log')
F={2:2*v[-7]+v[-8],5:2*v[-11]+v[-20],13:v[-52]+2*v[-51]+2*v[-43]}
F[20]=F[5]@(T[2]-I)+2*v[-11]+2*v[-31]
assert not ((F[20]-v[-80]-2*v[-44]-2*v[-31])%q).any()
Y=read(b/'curve/tangents.json')
nu=read(Path('evidence/nu.json'))
beta=V(read(Path('height/beta-recovered.json')))
for n in T:assert not ((T[n]@beta-beta@T[n].T)%q).any()
tr={n:int(T[n].trace()%q)-q for n in F}
assert tr=={2:-16,5:-33,13:-27,20:-46}
lift=solve(I-T[293],I)
def dot(x,y):return int(x@y%q)
def cross(x,y):return np.cross(x,y)
out={}
def small(t,Q,L):
    # Find an exact integral witness using infinity norm shells.
    for z in range(1,120):
        for i in range(-z,z+1):
            for j in range(-z,z+1):
                k,r=divmod(-int(i*t[0]+j*t[1]),int(t[2]))
                if r or max(abs(i),abs(j),abs(k))!=z:continue
                w=V([i,j,k])
                if not dot(w,Q) and dot(w,L):return w
    raise ArithmeticError
for D in ('-7','-11','-28','-43','-163'):
    d=int(D);e=V0['e'+D];y=v[d]
    assert np.array_equal(e,Y[D]['tangent'])
    ns=Y[D]['indices']
    t=V([tr[n] for n in ns])
    h=e@beta%q
    Q=V([dot(h,e@T[n]) for n in ns])
    H=V([dot(h,(F[n]-2*(y@T[n]))%q@lift) for n in ns])
    s=V(nu[D]);L=(s-H)%q
    det=dot(cross(t,Q),L)
    assert det and gcd(*t)==1
    # t wedge (L+uQ)=0 would be necessary, including u=0
    ok=[u for u in range(q) if not (cross(t,L+u*Q)%q).any()]
    assert not ok
    w=small(t,Q,L)
    assert w@t==0 and not dot(w,Q)
    print(D,ns,'t',t.tolist(),'nu',s.tolist(),'H',H.tolist(),'Q',Q.tolist(),'det',det,'survivors',ok)
    print('minimal infinity norm',w.tolist(),'nu,H,Q,L',*[dot(w,r) for r in (s,H,Q,L)])
    out[D]=dict(indices=ns,t=t.tolist(),nu=s.tolist(),Q=Q.tolist(),H=H.tolist(),L=L.tolist(),det=det,minimum=w.tolist(),L_min=dot(w,L))
orig=read(c/'fixed/five.json')
assert set(out)==set(orig)
for D,row in out.items():
    r=orig[D]
    assert all(row[k]==r[k] for k in ('indices','nu','Q','H','L','det'))
    w=V(r['coeff'])
    assert not w@V(row['t']) and not dot(w,V(row['Q']))
    assert all(dot(w,V(row[k]))==r[k+'Z'] for k in ('nu','H','L')) and r['LZ']
    print('archived certificate',D,w.tolist(),r['nuZ'],r['HZ'],0,r['LZ'])
Path('evidence/reconstructed.json').write_text(json.dumps(out,indent=1))
print('PASS 5 x 293 scalar conditions including zero')

