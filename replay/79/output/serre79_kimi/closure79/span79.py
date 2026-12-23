from pathlib import Path
from flint import nmod_mat as N,nmod_poly as P,fmpz_mat as Z
from math import isqrt
import json,os,sys
if not __debug__:raise RuntimeError('assertions required')
here=Path(__file__).resolve().parent;rankdir=here.parent/'rank79';q=317;g=228;p=79;d=527
Z0=json.loads((rankdir/'integral79.json').read_bytes());block=json.loads((rankdir/'block79.json').read_bytes())
C=P([u%q for u in Z0['P']],q);dC=C.derivative();unit,dCi,_=dC.xgcd(C);assert unit==1
K=N(block['K'],q);v=N([[x] for x in block['v']],q);J=block['J']
def take(M):return N([row for i,row in enumerate(M.tolist()) if i in J],q)
D=take(K).inv()
def obtain(n):
    path=(rankdir if n<p or n==q else here)/f'matrix{n}.txt'
    e,t=path.read_text().splitlines();assert e=='1'
    A=Z(json.loads(t.replace('~',''))).transpose();assert A.ncols()==A.nrows()==d
    return N(A.tolist(),q)
def coords(n):
    A=obtain(n);y=A*v;r=D*take(y);assert K*r==y
    return P([int(x) for x in r.entries()],q)
def main():
    T={1:P([1],q)};raw={}
    for n in range(2,301):
        if n%p==0:continue
        f=next(k for k in range(2,n+1) if n%k==0)
        if f==n:
            if n<p:T[n]=P(Z0['T'][str(n)],q)*dCi%C
            else:T[n]=coords(n);raw[str(n)]=list(map(int,T[n].coeffs()))
            if n==83:print('first new prime coordinates verified',flush=True)
        else:
            w=n//f;T[n]=(T[w]*T[f]-(f*T[w//f] if w%f==0 else 0))%C
    ns=[n for n in range(2,301) if n%p and isqrt(n)**2!=n]
    def matrix(L):return N([[int(T[n][j]) for j in range(g)] for n in L],q)
    R=matrix(ns);rref,r=R.transpose().rref();assert r==g
    piv=[next(j for j in range(rref.ncols()) if rref[i,j]) for i in range(r)]
    selected=[ns[i] for i in piv];A=matrix(selected);assert A.det()
    out=dict(stage='hecke_indices',limit=300,ns=ns,selected=selected,extra=[n for n in ns if n not in selected],pivot_determinant=int(A.det()),coordinates={str(n):list(map(int,T[n].coeffs())) for n in ns},new_prime_coordinates=raw)
    tmp=here/'hecke_indices.tmp.json';tmp.write_text(json.dumps(out,separators=(',',':')),encoding='ascii');os.replace(tmp,here/'hecke_indices.json')
    print('indices',len(ns),'selected',len(selected),'extra',len(out['extra']),'max',max(ns),'det',out['pivot_determinant'],flush=True)
    print('PASS all Hecke coordinates through 300',flush=True)
if __name__=='__main__':main()
