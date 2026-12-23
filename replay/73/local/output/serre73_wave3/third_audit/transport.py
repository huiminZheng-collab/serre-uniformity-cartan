"""Cartier normalization and trace along the four cyclic Hecke correspondences at the five centres."""
from source73 import *
def combine(u,F,P,N):
    by=defaultdict(list)
    for a,(i,j) in zip(u,P):
        if a:by[i].append((j,a))
    return sum((F[i].mul_low(sum((F[j]*int(a) for j,a in z),po([])),N) for i,z in by.items()),po([]))
def expand():
    H=load('eta_raw.json');P=load('pairs.json');jobs=plan()
    images={D:{str(n):[0]*(841+degree[n]) for n in t['indices']} for D,t in tests.items()}
    certificates=[]
    for b,N in sorted(lengths().items(),key=lambda u:-u[1]):
        F=get(b)
        I=list(range(1,1+(N-1)//q))
        assert [int(f[0]) for f in F]==A[b-1]
        hi=jets(F,[i*q for i in I])*C
        lo=jets(F,I)*C
        assert hi==lo*mat(read("T293.json"))
        J={}
        for D,eta in H.items():
            v=combine(eta['u'],F,P,N).mul_low(lin(eta['s'],F).inverse_series_trunc(N),N)
            assert (int(v[0])*36+1)%q==0
            for n,a,e,sign,K in jobs[b]:
                if str(n) not in images[D]:continue
                row=images[D][str(n)]
                for k in range(K+1):
                    row[a*k]=(row[a*k]+sign*a*int(v[e*k]))%q
            J[D]=[(int(v[i*q])-int(v[i]))%q for i in I]
        certificates.extend([[b,i,[J[D][k] for D in H]] for k,i in enumerate(I)])
        if b in (11,28,29,36) or b%5==0:note('expanded',b,N)
    for D,V in images.items():
        for n,row in V.items():assert (36*row[0]+degree[int(n)])%q==0
    save('eta_trace.json',images)
    save('eta_jets.json',dict(col=list(H),rows=certificates))
def correction():
    Z=load('eta_jets.json')
    F0={a:get(a,65) for a in range(1,37)}
    L=mat([[int(f[i]) for f in F0[b]] for b,i,_ in Z['rows']])*C
    T=mat(read('T293.json'))
    A=L-L*T
    R=mat([r[-1] for r in Z['rows']])
    I=piv(A.transpose())
    assert len(I)==g
    X=pick(A.tolist(),I).solve(pick(R.tolist(),I))
    assert A*X==R
    note('Cartier checked',A.nrows(),A.rank(),X.ncols())
    res=dict(zip(Z['col'],table(X.transpose())))
    save('eta_correction.json',res)
    return res
def certify(F,B,P,S,y,row,n):
    N=841+degree[n]
    assert len(row)==N
    raw=po(row)
    d=degree[n]+10
    Y=rows([f.mul_low(raw,N) for f in F[:d]],N)
    A=Y-rows(B,N)*recover(S,Y)
    K=kernel(A)
    e=mat([y[:d]])*K
    j=next(i for i,a in enumerate(vec(e)) if a)
    x=vec(mat([[row[j]] for row in K.tolist()])*pow(int(e[0,j]),-1,q))
    assert dot(x,y)==1
    t=lin(x,F).mul_low(raw,N)
    W=vec(recover(S,rows([t],841)))
    assert lin(W,B).truncate(N)==t
    v=dot(W,[y[i]*y[j]%q for i,j in P])
    return dict(lambda_coeff=x,image_coeff=W,raw=v,kdim=K.ncols())
def evaluate():
    T2=mat(read('T2.json'));T5=mat(read('T5.json'))
    S=load('eta_trace.json');C0=correction()
    P=load('pairs.json');F=get(1,cut);B=[F[i].mul_low(F[j],cut) for i,j in P];R=cross(B)
    span=json.loads((base2.parent/'serre73_wave1/rank/span73.json').read_bytes())['T']
    W={};result={}
    for D,z in all_y.items():
        y=z['point']
        e=z['tangent']
        v=vec(mat([y])*C)
        i=next(i for i,u in enumerate(v) if u)
        rho=e[i]*pow(p*v[i],-1,q)%q
        assert rho and [rho*p*b%q for b in v]==e
        # Independent Hecke action on the holomorphic correction.
        V=mat([v]);L=[]
        for _ in range(g):
            L.append(vec(V))
            V=V*T5
        K=mat(L);wt=mat([C0[D]]).transpose()
        vals=[];W[D]={}
        for n in z['indices']:
            witness=certify(F,B,P,R,y,S[D][str(n)],n)
            W[D][str(n)]=witness
            X=mat([span[str(n)]])*K
            if n==20:
                X-=mat([v])*T5
                assert X==mat([v])*(T2*T2-(T2**0)*3)*T5
            if n==2:assert X==mat([v])*T2
            if n==5:assert X==mat([v])*T5
            val=(witness['raw']+int((X*wt)[0,0]))*rho%q
            vals.append(val)
        s=(-2*dot(tests[D]['coeff'],vals))%q
        note(D,z['indices'],'rho',rho,'img / dj',vals,'minus twice weighted',s)
        result[D]=dict(indices=z['indices'],image=vals,minus_two=s,rho=rho)
    save('eta_certificate.json',W)
    save('image_results.json',result)
    note('PASS')
if __name__=='__main__':
    if '--eval' not in sys.argv:expand()
    evaluate()
