"""Independent exact basis, Hecke and height transport audit. Python 3, NumPy."""
from pathlib import Path
from array import array
from math import isqrt
from functools import cache
import numpy as np,sys,json
if not __debug__ or sys.byteorder!='little' or array('Q').itemsize!=8: raise RuntimeError()
p,q,g=73,293,193
w=Path(__file__).resolve().parent.parent/'evidence/source/level73'
one,two,three=[w/f'serre73_wave{i}' for i in range(1,4)]
def read(f):return json.loads(f.read_bytes())
def mat(f):return np.array(read(f),dtype=np.int64)
C=two/'curve'
chosen=read(C/'chosen.json')
basis=read(C/'basis.json')
B=np.array(basis['C'],dtype=np.int64)
def elimination(M):
    A=M.copy()%q
    k=0; det=1
    for j in range(A.shape[1]):
        ind=np.flatnonzero(A[k:,j])
        if not len(ind):continue
        i=k+ind[0]
        if i!=k:
            A[[i,k]]=A[[k,i]]
            det=-det
        u=int(A[k,j]);det=det*u%q
        A[k]=A[k]*pow(u,-1,q)%q
        A[k+1:]=(A[k+1:]-A[k+1:,j,None]*A[k])%q
        k+=1
    return k,det%q if k==min(A.shape) else 0
def det(M):
    r,d=elimination(M)
    assert M.shape[0]==M.shape[1]==r
    return d
def tate(a,N):
    # Perform convolution by Kronecker substitution using 64-bit digits.
    assert 2*74*(q-1)**2*N<2**64
    z=[pow(16,a*i%p,q) for i in range(p)]
    e={};half=pow(2,-1,q)
    for c in range(p):
        for d in range(0 if c else 1,p):
            co=array('Q',[0])*N
            co[0]=((z[d]+1)*pow(2*z[d]-2,-1,q) if c==0 else c*pow(p,-1,q)-half)%q
            for sign in (1,-1):
                for m in range((sign*c)%p or p, N,p):
                    for r,j in enumerate(range(m,N,m),1):
                        co[j]=(co[j]-sign*z[sign*d*r%p])%q
            e[c,d]=int.from_bytes(co,'little')
    res={}
    mask=(1<<(64*N))-1
    for b in sorted({b for b,k in chosen}):
        shells=[0]*37
        for (c,d),x in e.items():
            h=(d*d-5*c*c)%p
            h=min(h,p-h)
            if (c,d)<((-c)%p,(-d)%p):
                shells[h]+=x*(e[(b*c+d)%p,(b*d+5*c)%p]+e[(b*c-d)%p,(b*d-5*c)%p])
        T=np.array([array("Q",(v&mask).to_bytes(8*N,'little')) for v in shells],dtype=np.int64)%q
        for bb,k in chosen:
            if bb==b:
                res[b,k]=np.array([2*(z[k*i%p]+z[-k*i%p]) for i in range(37)])@T%q
    return np.stack([res[b,k] for b,k in chosen],axis=1)
def check_tate():
    X=tate(1,421)
    assert elimination(X)[0]==228
    A=np.concatenate([tate(i,1) for i in range(1,37)])
    assert np.array_equal(A,basis['A']) and elimination(A)[0]==35
    assert not np.any(A@B%q)
    U=X[1:g+1]@B%q
    print('dim 228, residue rank 35, first g regular det',det(U),flush=True)
    for l in (2,3,5):
        Y=tate(pow(l,-1,p),l*g+1)[l::l].copy()
        Y[l-1::l]+=l*tate(l,g//l+1)[1:]
        D=mat(C/f'T{l}.json')
        assert np.array_equal(Y@B%q,U@D%q)
        print('T',l,'all entries checked against recomputed Tate products',D.trace()%q,flush=True)
def check_height():
    T=mat(C/'T5.json');A=mat(C/'T293.json')
    assert (det(A),det(np.eye(g,dtype=np.int64)-A))==(71,195)
    assert not np.any((T@A-A@T)%q)
    V={}
    for D,js in [(43,[61]),(31,[224,225,249]),(83,[103,122,182])]:
        v=np.zeros(g,dtype=np.int64)
        for j in js:
            data=read(two/f'logs/logs/-{D}_{j}.json')
            assert np.array_equal(np.array(data['tan'])@A%q,data['cartier'])
            v+=np.array(data['log'])
        r=[v%q]
        for i in range(g-1):r.append(r[-1]@T%q)
        V[D]=np.stack(r)
        print('D',D,'Krylov det',det(V[D]),flush=True)
    assert [det(V[x]) for x in V]==[64,6,180]
    span=read(one/'rank/span73.json')
    ms=[n for n in range(2,230) if n%p and isqrt(n)**2!=n]
    assert len(ms)==211
    R=np.stack([span['T'][str(n)] for n in ms]).astype(np.int64)
    assert det(R[[ms.index(j) for j in span['selected']]])==48
    H=two/'height'
    beta=mat(H/'beta.json')
    assert det(beta)==263 and np.array_equal(beta,beta.T)
    assert not np.any((T@beta-beta@T.T)%q) and not np.any((A@beta-beta@A.T)%q)
    # Compute the 633 predicted mixed scalars directly via beta. No stored moments.
    brandt={};red={}
    for s in (H/'brandt.out').read_text().splitlines():
        if s.startswith('BRANDT=') or s.startswith('CM='):
            m,t=json.loads(s.split('=')[1]);(brandt if s.startswith('B') else red)[m]=np.array(t,dtype=np.int64)
    I=np.eye(6,dtype=np.int64)
    @cache
    def S(n):
        if n==1:return I
        if n in brandt:return brandt[n]
        l=next(i for i in brandt if n%i==0)
        return brandt[l]@S(n//l)-(l*S(n//l//l) if n%(l*l)==0 else 0)
    d={a:((q+1)*I-S(q))@red[-a] for a in V}
    for a,b in [(43,31),(43,83),(31,83)]:
        pred=R@(V[b]@beta@V[a][0]%q)%q
        rows=np.array([[int(v) for v in s.split()] for s in (H/f'h{a}_{b}.out').read_text().splitlines()],dtype=np.int64)
        assert np.array_equal(rows[:,0],ms)
        hor=rows[:,1]-2*rows[:,2]+rows[:,3]
        assert np.array_equal(hor%q,rows[:,4])
        assert all(pred[i]==(hor[i]+124*(d[a]@S(m)@d[b]))%q for i,m in enumerate(ms))
        print(a,b,len(ms),'equations',pred[:5],flush=True)
if __name__=='__main__':
    check_height()
    check_tate()
    print('PASS')
