import json,sys,time,os
from pathlib import Path
from flint import nmod_poly as Poly,nmod_mat as Mat
from array import array
if not __debug__:raise RuntimeError('enable assertions')
p=79;q=317;g=228;zeta=10;nu=3;h=266;c=39;half=40;mdeg=493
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
def write(f,x):
    tmp=here/(str(f)+'.tmp')
    tmp.write_text(json.dumps(x,separators=(',',':')),encoding='ascii')
    os.replace(tmp,here/f)
def jets(F,idx):return mat([[int(f[i]) for f in F] for i in idx])
def products(a,N,chosen):
    z=[pow(zeta,a*i%p,q) for i in range(p)]
    den=pow(2*p,-1,q)
    e={}
    labels=[(u,v) for u in range(half) for v in (range(p) if u else range(1,half))]
    for u,v in labels:
        t=[0]*N
        t[0]=((2*u-p)*den if u else (z[v]+1)*pow(2*z[v]-2,-1,q))%q
        for k in range(u or p,N,p):
            for d in range(1,(N-1)//k+1):t[k*d]-=z[d*v%p]
        for k in range(p-u,N,p):
            for d in range(1,(N-1)//k+1):t[k*d]+=z[-d*v%p]
        e[u,v]=po(t)
    def get(u,v):
        u%=p;v%=p
        if u>=half or u==0 and v>=half:return -e[-u%p,-v%p]
        return e[u,v]
    ans={}
    for b in sorted(set(b for b,k in chosen)):
        groups=[po([]) for _ in range(half)]
        for u,v in labels:
            w=(v*v-nu*u*u)%p
            r=min(w,p-w)
            y=get(b*u+v,b*v+nu*u)+get(b*u-v,b*v-nu*u)
            groups[r]+=e[u,v].mul_low(y,N)
        for B,k in chosen:
            if B!=b:continue
            ans[b,k]=sum(((z[k*i%p]+z[-k*i%p])*groups[i] for i in range(1,half)),po([]))*2
        print('Tate',a,N,'b',b,'ready',time.ctime(),flush=True)
    return [ans[b,k] for b,k in chosen]
def base(a,N):return products(a,N,read('chosen.json'))
def choose():
    ch=[(b,k) for b in range(1,17) for k in range(1,half)]
    F=products(1,mdeg+2,ch)
    I=piv(jets(F,range(mdeg+1)))
    print('dim',len(I),flush=True)
    assert len(I)==h
    ch=[ch[i] for i in I];write('chosen.json',ch)
    print('choice',[(b,[k for a,k in ch if a==b]) for b in range(1,17)],flush=True)
    A=mat([[int(f[0]) for f in products(a,1,ch)] for a in range(1,c+1)])
    C=kernel(A)
    assert A.rank()==c-1 and C.ncols()==g
    F=[F[i] for i in I]
    ix=[i+1 for i in piv((jets(F,range(1,mdeg+1))*C).transpose())]
    print('last cusp pivot',ix[-1],flush=True)
    write('basis.json',dict(A=table(A),C=table(C),idx=ix,mdeg=mdeg))
    write('stage_curve.json',dict(stage='basis',p=p,q=q,g=g,h=h,cusps=c,mdeg=mdeg,last_pivot=ix[-1]))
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
            tmp=here/'long.tmp'
            with tmp.open('wb') as f:
                for l in F:f.write(array('H',(int(l[i]) for i in range(N))).tobytes())
            os.replace(tmp,here/'long.bin')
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
