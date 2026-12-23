"""Xns+(73) over F293; adapted from codex71_curve/forms.py. Weight two, norm-shell Eisenstein products, full or short Tate expansions."""
import json,sys,time,os
from pathlib import Path
from flint import nmod_poly as Poly,nmod_mat as Mat
from array import array
from functools import lru_cache
if not __debug__:raise RuntimeError('enable assertions')
p=73;q=293;g=193;zeta=16;nu=5;h=228;c=36
here=Path(__file__).resolve().parent
def mat(a):return Mat(a,q)
def po(a):return Poly(a,q)
def vec(M):return list(map(int,M.entries()))
def table(M):return [list(map(int,x)) for x in M.tolist()]
def piv(R):
    r,d=R.rref()
    return [next(i for i in range(j,r.ncols()) if r[j,i]) for j in range(d)]
def kernel(A):
    B,d=A.nullspace()
    return mat([r[:d] for r in B.tolist()])
def read(f):return json.loads((here/f).read_bytes())
def write(f,x):(here/f).write_text(json.dumps(x,separators=(',',':')))
def jets(F,idx):return mat([[int(f[i]) for f in F] for i in idx])
def products(a,N,chosen):
    z=[pow(zeta,a*i%p,q) for i in range(p)]
    half=pow(2,-1,q); den=pow(2*p,-1,q)
    e={}
    labels=[(u,v) for u in range(37) for v in (range(p) if u else range(1,37))]
    for u,v in labels:
        t=[0]*N
        t[0]=((2*u-p)*den if u else (z[v]+1)*pow(2*z[v]-2,-1,q))%q
        for k in range(u or p,N,p):
            for d in range(1,(N-1)//k+1):t[k*d]-=z[d*v%p]
        for k in range(p-u,N,p):
            for d in range(1,(N-1)//k+1):t[k*d]+=z[-d*v%p]
        f=po(t)
        e[u,v]=f
    def get(u,v):
        u%=p;v%=p
        if u>=37 or u==0 and v>=37:return -e[-u%p,-v%p]
        return e[u,v]
    ans={}
    for b in sorted(set(b for b,k in chosen)):
        groups=[po([]) for _ in range(37)]
        for u,v in labels:
            w=(v*v-nu*u*u)%p
            r=min(w,p-w)
            y=get(b*u+v,b*v+nu*u)+get(b*u-v,b*v-nu*u)
            groups[r]+=e[u,v].mul_low(y,N)
        for B,k in chosen:
            if B!=b:continue
            ans[b,k]=sum(((z[k*i%p]+z[-k*i%p])*groups[i] for i in range(1,37)),po([]))*2
        if N>5000: print('Tate',a,N,'b',b,'ready',time.ctime(),flush=True)
    return [ans[b,k] for b,k in chosen]
def base(a,N):return products(a,N,read('chosen.json'))
def choose():
    ch=[(b,k) for b in range(1,9) for k in range(1,37)]
    F=products(1,422,ch)
    I=piv(jets(F,range(421)));print('dim',len(I),flush=True)
    assert len(I)==228
    ch=[ch[i] for i in I];write('chosen.json',ch)
    print('choice',[(b,[k for a,k in ch if a==b]) for b in range(1,9)],flush=True)
    A=mat([[int(f[0]) for f in products(a,1,ch)] for a in range(1,37)])
    C=kernel(A)
    assert A.rank()==35 and C.ncols()==193
    F=[F[i] for i in I]
    ix=[i+1 for i in piv((jets(F,range(1,421))*C).transpose())]
    print('last cusp pivot',ix[-1],flush=True)
    write('basis.json',dict(A=table(A),C=table(C),idx=ix))
def hecke(rs):
    dat=read('basis.json');C=mat(dat['C']);ix=dat['idx']
    low=jets(base(1,ix[-1]+1),ix)*C
    assert low.rank()==g
    out={}
    for r in rs:
        fname='T'+str(r)+'.json'
        N=1+ix[-1]*r
        F=base(pow(r,-1,p),N)
        if r==q:
            with open(here/'long.bin','wb') as f:
                for l in F:
                    f.write(array('H',(int(l[i]) for i in range(N))).tobytes())
        U=jets(F,[i*r for i in ix])
        if r<=ix[-1]:
            G=base(r,ix[-1]//r+1)
            U+=r*mat([[int(f[k//r]) if k%r==0 else 0 for f in G] for k in ix])
        T=low.solve(U*C)
        assert all(T*V==V*T for V in out.values())
        out[r]=T;write(fname,table(T))
        P=T.charpoly()
        print('T',r,'trace',sum(int(T[i,i]) for i in range(g))%q,'detI-T',int(P(1)),'disc-unit',P.gcd(P.derivative()).degree()==0,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='choose':choose()
    else:hecke([int(i) for i in sys.argv[1:]])