"""Level 79: two cusp-only angular correspondences, ordinary Hecke C2 or C4, no C12 or C16."""
import json,sys,math,itertools
from pathlib import Path
from functools import cache
from flint import nmod_mat as NN, nmod_poly as pp, fmpz_mat as Z
import numpy as np
if not __debug__: raise RuntimeError('assertions required')
home=Path(__file__).resolve().parent
root=home.parent
d=root/'serre79_kimi'
k=d/'closure79'
a=d/'third_kind79'
s=root/'codex_1722/main79'
p,q,c,g,nu,zeta=79,317,39,228,3,10
def read(f):return json.loads(f.read_bytes())
def M(x):return NN(x,q)
def vec(m):return list(map(int,m.entries()))
def piv(m):
    r,l=m.rref()
    return [next(j for j in range(i,r.ncols()) if r[i,j]) for i in range(l)]
def col(x):return M([x]).transpose()
def mat(n):return M(read(k/f'T{n}.json'))
def kry(v,T):
    a=M([v]);out=[]
    for _ in range(g):
        out.append(vec(a));a=a*T
    return M(out)
def beta():
    A=read(k/'hecke_indices.json')
    ns=A['ns']
    X=[A['coordinates'][str(i)] for i in ns]
    X=[v+[0]*(g-len(v)) for v in X]
    V={l:Z(t) for l,t in (json.loads(x[7:]) for x in (k/'brandt.out').read_text().splitlines() if x.startswith('BRANDT='))}
    @cache
    def B(n):
        if n==1:return V[2]**0
        l=next(j for j in V if n%j==0);m=n//l
        return V[l]*B(m)-(l*B(m//l) if m%l==0 else 0*V[l])
    U=[vec(B(n)) for n in ns]
    cols=piv(M(U))
    assert len(cols)==Z(U).rank()==7
    R=[x+[b[i] for i in cols] for x,b in zip(X,U,strict=True)]
    # Use decreasing n, to get a different subsystem from the first separation experiment.
    ix=[len(ns)-1-i for i in piv(M(R[::-1]).transpose())]
    assert len(ix)==g+7
    W=M([R[i] for i in ix])
    P=M(W.inv().tolist()[:g])
    assert (P*M([U[i] for i in ix])).rank()==0 and P*M([X[i] for i in ix])==mat(7)**0
    h={}
    for line in (home/'height/fresh11_67.txt').read_text().splitlines():
        n,u,v,w,t=map(int,line.split())
        assert (u-2*v+w)%q==t and n not in h
        h[n]=t
    assert set(h)==set(ns)
    sol=W.solve(col([h[ns[i]] for i in ix]))
    assert M(R)*sol==col([h[i] for i in ns])
    mu=vec(sol)[:g]
    T=mat(7);f=T.charpoly();assert f.gcd(f.derivative()).degree()==0
    for i in range(g-1):mu.append(-sum(int(f[j])*mu[i+j] for j in range(g))%q)
    H=M([mu[i:i+g] for i in range(g)])
    A=read(k/'sums.json')
    first,second=(kry(A[t],T) for t in ('-11','-67'))
    result=first.inv()*H*second.inv().transpose()
    assert result==result.transpose() and T*result==result*T.transpose()
    print('Brandt reverse minor',W.det(),'Krylov determinants',first.det(),second.det(),'beta',result.det(),flush=True)
    assert result==M(read(k/'beta.json')) and result.det()==176
    return result

def rep(x):return min(x%p,-x%p)
def clean():
    assert pow(nu,39,p)==p-1 and pow(zeta,p,q)==1 and zeta!=1
    bad={rep((b*b*pow(nu*D,-1,p)*m-1)*pow(w,-1,p)) for D,m,w in ((-1,2,1),(-3,3,2)) for b in range(p)}
    assert set(range(2,40))-bad=={23,26}
    assert {r for r in range(2,40) if all(pow((2*(1+t*r)+D)%p,39,p)==1 for D in (-4,-3) for t in (-1,1))}=={23,26}
def phases(r,N):
    y=np.zeros((N,c,c),dtype=np.int64)
    for i in range(1,c+1):
        found=[]
        for j in range(1,c+1):
            for t in range(p):
                if rep((nu*(i*i+j*j)-t*t)*pow(2*nu*i*j,-1,p))==r:
                    found.append((j,t))
                    y[:,i-1,j-1]+=[pow(zeta,e*t%p,q) for e in range(N)]
        assert len(found)==80 and len([1 for j,t in found if j==i and t])==4
        assert (i,0) not in found
    assert np.array_equal(y.transpose(0,2,1),y)
    return y%q
def transform(Y,x):
    z=(Y @ x.transpose(1,0,2))%q
    return z.transpose(1,0,2)
def trim(X):return M(X.reshape((-1,X.shape[-1])).tolist())
def trace(A,r,n):
    # T_r for prime r, or the cyclic C4=T4-1.
    y=np.zeros((c,n,A.shape[2]),dtype=np.int64)
    for b in range(1,c+1):
        for t in range(1,r+1):
            if r%t:continue
            e=r//t
            ix=rep(b*t*pow(e,-1,p))-1
            for i in range(0,n,t):
                y[b-1,i]+=t*A[ix,e*i//t]
    if r==4:y-=A[:,:n]
    return y%q
def invrows(X):
    i=piv(X.transpose());assert len(i)==X.ncols()
    a=X.tolist()
    return i,M([a[z] for z in i]).inv()
def solve(A,B):
    i,L=A
    b=B.tolist()
    return L*M([b[t] for t in i])
def stack(mats):
    return M([r for a in mats for r in a.tolist()])
def polmat(v,n):
    return M([[int(f[i]) for f in v] for i in range(n)])
def readbase(n):
    tabs=[]
    for b in range(1,c+1):
        v=np.fromfile(a/f'cusps/cusp{b}.bin',dtype='<u2').reshape(266,-1)
        assert v.shape[1]>=n
        tabs.append(v[:,:n].T)
    return np.array(tabs,dtype=np.int64)
def run():
    clean()
    beta0=beta()
    T=mat(7);Tq=mat(317);I=T**0
    assert Tq.det()==30 and (I-Tq).det()==137
    inv=(I-Tq).inv()
    dt=read(k/'tangents.json');centres=sorted(dt,key=lambda z:-int(z))
    def projective(z):
        u=pow(next(x for x in z if x),-1,q)
        return [u*x%q for x in z]
    v={}
    for D in centres:
        data=read(k/(f"logs/{D}_{dt[D]['j']}.json" if D in ('-4','-11','-16','-67') else f'ss{-int(D)}.json'))
        assert data['D']==int(D) and data['j']==dt[D]['j']
        assert projective(data['point'])==projective(dt[D]['point'])
        assert data.get('tan',data.get('tangent'))==dt[D]['tangent']
        assert vec(M([data['cartier']]))==vec(M([dt[D]['tangent']])*Tq)
        v[D]=data['log']
    assert all(v[D]==l for D,l in read(k/'sums.json').items())
    b=read(k/'basis.json');C=M(b['C'])
    n=29
    assert c*n>2*493+80
    tate=readbase(1+7*(n-1))
    tac=tate[:,:n]
    assert tac[:,0].tolist()==b['A'] and (M(b['A'])*C).rank()==0
    allreg=tate@np.array(b['C'],dtype=np.int64)%q
    reg=allreg[:,:n]
    X=trim(reg);invX=invrows(X)
    jets=[read(a/f'normalized/cusp{j}.json')['jets'] for j in range(1,c+1)]
    vals=np.asarray([[data['center'+D][:4*n] for D in centres] for data in jets],dtype=np.int64).transpose(0,2,1)
    assert np.all((vals[:,0,:]*39+1)%q==0)
    pairs=read(k/'powers.json')[0]
    forms=[[pp(list(map(int,v)),q) for v in t.T] for t in tac]
    Q=stack([polmat([f[i].mul_low(f[j],n) for i,j in pairs],n) for f in forms])
    assert Q.ncols()==759
    invQ=invrows(Q)
    print('cusp bases',X.rank(),Q.rank(),flush=True)
    ops={2:mat(2),4:mat(2)**2-3*I}
    nuvals={}
    for r in (2,3,4,7,23,26):
        if r in (23,26):
            Y=phases(r,n)
            B=trim(transform(Y,reg))
        else:B=trim(trace(allreg,r,n))
        U=solve(invX,B)
        assert X*U==B and U*T==T*U and U*beta0==beta0*U.transpose()
        tr=sum(int(U[i,i]) for i in range(g))%q
        print('operator',r,'trace',tr,'rank',U.rank(),flush=True)
        if r in (3,7):
            assert U==mat(r)
            continue
        if r in (2,4):assert U==ops[r] and tr=={2:-18,4:-34}[r]%q
        else:assert tr==2
        ops[r]=U
        # Project to degree zero against the mean cusp divisor.
        if r in (23,26):
            w=(-2*transform(Y,vals[:,:n]))%q
            assert np.all((39*w[:,0,:]-160)%q==0)
        else:
            outer=read(s/f'O{4*r}/normalized.json')['jets']
            fixed=np.asarray([outer[str(j)][:n] for j in range(1,c+1)],dtype=np.int64)
            for D in (('-4','-8') if r==2 else ('-16',)):
                fixed+=vals[:,:n,centres.index(D)]
            w=(fixed[:,:,None]-2*trace(vals,r,n))%q
            assert np.all((39*w[:,0,:]+(36 if r==2 else 29))%q==0)
        nuvals[r]={}
        for i,D in enumerate(centres):
            if (r==2 and D in ('-4','-8')) or (r==4 and D=='-16'):continue
            z=dt[D]
            A=stack([polmat([f.mul_low(pp(list(map(int,ww)),q),n) for f in ff],n) for ww,ff in zip(w[:,:,i],forms,strict=True)])
            R=solve(invQ,A)
            K,m=(A-Q*R).nullspace()
            assert m>=266-80
            y=z['point'];y2=[y[i]*y[j]%q for i,j in pairs]
            e=vec(M([y])*C)
            j=next(j for j,x in enumerate(e) if x)
            scale=z['tangent'][j]*pow(p*e[j],-1,q)%q
            assert scale and [scale*p*x%q for x in e]==z['tangent']
            den=vec(M([y])*K); num=vec(M([y2])*R*K)
            idx=next(i for i,x in enumerate(den) if x)
            u=scale*num[idx]*pow(den[idx],-1,q)%q
            assert all((scale*a-u*b)%q==0 for a,b in zip(num,den,strict=True))
            assert ((A-Q*R)*K).rank()==0
            nuvals[r][D]=u
        print('nu',nuvals[r],flush=True)
        if r in (2,4):assert nuvals[r]=={D:z['nu'] for D,z in read(s/f'nu{r}.json').items()}
    traces={2:-18,4:-34,23:2,26:2}
    F={2:M([read(s/'O8.json')['v']])+M([v['-8']])+M([v['-4']]),
       4:M([read(s.parent/'agent79/O16_certificate.json')['v']])+M([v['-16']]),
       23:M([[0]*g]),26:M([[0]*g])}
    out={}
    for D in centres:
        t=M([dt[D]['tangent']]);l=M([v[D]])
        def pairing(z):return int((t*beta0*z.transpose())[0,0])
        ans={}
        for r,U in ops.items():
            if D not in nuvals[r]:continue
            Q1=pairing(t*U)
            H=pairing((F[r]-2*l*U)*inv)
            ans[r]=[traces[r],Q1,nuvals[r][D],H,(nuvals[r][D]-H)%q]
        tests={}
        for r in (2,4):
            if r not in ans:continue
            G=[ans[x] for x in (r,23,26)]
            x,y,z=([w[i] for w in G] for i in (0,1,4))
            det=int(M([x,y,z]).det())
            # Short primitive integer lift of the null vector of the first two rows.
            def lifts():
                for a0 in range(1,100):
                    for b0 in range(-100,101):
                        c0=-(x[0]//2)*a0-b0
                        if (y[0]*a0+y[1]*b0+y[2]*c0)%q==0 and math.gcd(a0,b0,c0)==1:
                            yield [a0,b0,c0]
            coeff=min(lifts(),key=lambda v:(max(map(abs,v)),sum(map(abs,v))))
            assert sum(s*t for s,t in zip(x,coeff))==0 and sum(s*t for s,t in zip(y,coeff))%q==0
            L=sum(s*t for s,t in zip(z,coeff))%q
            assert (not det)==(not L)
            tests[r]=[det,coeff,L]
        print(D,tests,flush=True)
        out[D]=dict(columns=ans,tests=tests)
    assert all(any(t[0] for t in src['tests'].values()) for src in out.values())
    (home/'angles.json').write_text(json.dumps(out,indent=1),encoding='utf8')
    print('PASS one auxiliary CM pair, C2/C4 and U23,U26 only')
if __name__=='__main__':run()

