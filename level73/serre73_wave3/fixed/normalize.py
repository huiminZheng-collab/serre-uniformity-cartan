"""Cartier at 36 cusps. Evaluate F20 as T2 F5 - (Y_-20+O_-20)+2Y_-31 by exact pole clearing."""
from fixed import *
def expand(obj):
    low=[];high=[];diff=[];E={}
    for a in range(1,37):
        r=7 if a==11 else 6
        n=max(q*r+1,2010 if a==36 else 0)
        Y=cusp(a,n)
        assert [int(t[0]) for t in Y]==A[a-1]
        L=lin(obj['s'],Y);assert L[0]
        G=L.inverse_series_trunc(n)
        H=[Y[i].mul_low(Y[j],n) for i,j in m.P]
        Z={k:lin(v,H).mul_low(G,n) for k,v in obj['co'].items()}
        assert all((int(z[0])*36+degrees[k])%q==0 for k,z in Z.items())
        if a in (1,2,36):E[a]=(Y,Z)
        for i in range(1,r+1):
            low.append([int(t[i]) for t in Y])
            high.append([int(t[i*q]) for t in Y])
            diff.append([(int(t[i*q])-int(t[i]))%q for t in Z.values()])
    X=mat(low)*C;Y=mat(high)*C
    assert X*mat(read('T293.json'))==Y and X.rank()==g
    v=solve(left(X-Y),mat(diff))
    assert (X-Y)*v==mat(diff)
    say('Cartier rank',X.rank(),'tested',X.nrows())
    fix={}
    adj=dict(zip(obj['co'],table((C*v).transpose())))
    for a,(Y,Z) in E.items():
        fix[a]={k:u+lin(adj[k],Y) for k,u in Z.items()}
    out=fix[1]
    count=841+164
    out['20']=po([(int(fix[36]['5'][2*i])+(2*int(fix[2]['5'][i//2]) if i%2==0 else 0)+int(out['rem'][i]))%q for i in range(count)])
    assert (int(out['20'][0])*36+164)%q==0
    return out,dict(zip(obj['co'],table(v.transpose())))
def evaluate(obj):
    m.setup()
    E,adj=expand(obj)
    tests=read('one_test.json')
    centers=read('tangents.json')
    images=data('../third_audit/image_results.json')
    cert={};results={D:{'fix':[]} for D in centers}
    for n in ['2','5','13','20']:
        L=841+degrees[n];f=E[n].truncate(L)
        M=cols([v.mul_low(f,L) for v in m.W],L)
        N=solve(m.R2,M)
        R=M-cols(m.U,L)*N
        K=kernel(R)
        say('F',n,'degree bound',degrees[n],'kernel dim',K.ncols())
        assert K.ncols()>=228-degrees[n]
        ok=[D for D,w in centers.items() if int(n) in w['indices']]
        B=mat([centers[D]['point'] for D in ok])*K
        assert all(any(int(v) for v in a) for a in B.tolist())
        # Find one denominator valid simultaneously at every chosen centre.
        choose=Random(293+int(n))
        while True:
            x=vec(K*mat([[choose.randrange(q)] for _ in range(K.ncols())]))
            if all(dot(x,centers[D]['point']) for D in ok):break
        u=vec(N*mat([x]).transpose())
        assert lin(x,m.W).mul_low(f,L)==lin(u,m.U).truncate(L)
        cert[n]=dict(x=x,u=u,cusp=[int(f[j]) for j in range(L)])
        for D in ok:
            y=centers[D]['point'];e=centers[D]['tangent']
            t=vec(mat([y])*C);i=next(i for i,x0 in enumerate(t) if x0)
            rho=e[i]*pow(p*t[i],-1,q)%q
            assert [p*rho*v%q for v in t]==e and rho==images[D]['rho'] and rho
            val=rho*dot(u,[y[i]*y[j] for i,j in m.P])*pow(dot(x,y),-1,q)%q
            results[D]['fix'].append(val)
    for D,w in results.items():
        c0=tests[D]['coeff'];img=images[D]
        assert img['indices']==tests[D]['indices']
        w['image']=img['image']
        w['nu']=[(a-2*b)%q for a,b in zip(w['fix'],w['image'])]
        w['total']=dot(w['nu'],c0)
        assert w['total']==(dot(w['fix'],c0)+img['minus_two'])%q
        say(D,w)
    return dict(adj=adj,cert=cert,values=results)
if __name__=='__main__':
    z=evaluate(data(sys.argv[1] if len(sys.argv)>1 else 'raw.json'))
    put(sys.argv[2] if len(sys.argv)>2 else 'nu.json',z)
