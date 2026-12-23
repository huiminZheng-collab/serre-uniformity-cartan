from plans79 import *
import numpy as np,random
if not __debug__:raise RuntimeError('enable assertions')
A0=89;N=A0+p;target=7*mdeg+1-g
assert c*A0>7*mdeg and c*(A0-1)<7*mdeg
rng=random.Random(7929317)
def monomials(m=target+32):
    S=set()
    while len(S)<m:S.add(tuple(sorted(rng.randrange(h) for i in range(7))))
    L=sorted(S);rng.shuffle(L);return L
def prod(f,v):
    a=f[v[0]]
    for j in v[1:]:a=a.mul_low(f[j],N)
    return a
def matrices(mons):
    D=np.zeros((c,N,len(mons)),dtype=np.uint16)
    for b in range(1,c+1):
        f=get(b,N)
        for j,x in enumerate(mons):
            w=prod(f,x);D[b-1,:w.length(),j]=list(map(int,w.coeffs()))
        if b%6==0:note('jets',b)
    return D
def make():
    mons=monomials();D=matrices(mons);n=len(mons)
    E=mat(D[:,:p,:].reshape(c*p,n).tolist());K,d=E.nullspace()
    assert d>=target-c*p
    note('zero constraints rank',n-d,'kernel dim',d,'h0 bound',target-c*p)
    B=5;V=mat([[rng.randrange(q) if i<d else 0 for _ in range(B)] for i in range(n)])
    dens=K*V;assert (E*dens).rank()==0
    del K,E,V
    Y=mat(D[:,p:p+A0,:].reshape(c*A0,n).tolist())*dens
    low=mat(D[:,:A0,:].reshape(c*A0,n).tolist())
    Y=Y+low*dens*(744%q);assert (low*dens).rank()==B
    note('denominators distinct nonzero',B)
    R,r=mat(np.hstack((D[:,:A0,:].reshape(c*A0,n),np.asarray(Y.tolist(),dtype=np.uint16))).tolist()).rref()
    assert r==target,r;note('7M rank',r)
    nums=[[0]*B for _ in range(n)];k=0
    for i in range(r):
        while not R[i,k]:k+=1
        assert k<n and R[i,k]==1
        nums[k]=[int(R[i,n+j]) for j in range(B)];k+=1
    nums=mat(nums);assert low*nums==Y
    for i,(f,den) in enumerate(zip(nums.transpose().tolist(),dens.transpose().tolist())):
        save(f'j{i}.json',dict(monomials=mons,num=list(map(int,f)),den=list(map(int,den))))
    save('stage_jmap.json',dict(stage='jmap',degree=7,target_rank=target,candidate_monomials=n,certificates=B,A=A0,N=N))
    note('saved',B,'certificates')
def evaluate(R,r):
    from flint import nmod
    r=[nmod(int(t),q) for t in r];V=[]
    for ix in R['monomials']:
        t=r[ix[0]]
        for j in ix[1:]:t=t*r[j]
        V.append(t)
    def first(w):return sum((int(a)*b for a,b in zip(w,V) if a),0)
    d=first(R['den']);return None if d==0 else first(R['num'])/d
def check(R):
    W=R['monomials'];assert all(len(t)==7 and min(t)>=0 and max(t)<h for t in W)
    assert len(W)==len(R['num'])==len(R['den']);nz=0
    for b in range(1,c+1):
        f=get(b,N);P=[prod(f,v) for v in W]
        S=lambda z:sum((x*t for x,t in zip(z,P) if x),po([]))
        D=S(R['den']);U=S(R['num']);assert D.truncate(p).is_zero()
        assert all(int(U[i])==(int(D[p+i])+744*int(D[i]))%q for i in range(A0))
        nz+=int(D[p]!=0)
    assert nz;note('Tate certificate verified, first denominator terms nonzero at',nz,'cusps')
if __name__=='__main__':
    if '--check' not in sys.argv:make()
    check(load('j0.json'));note('PASS')
