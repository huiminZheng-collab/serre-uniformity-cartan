from part import *
def expand(name,raw):
    n=6*q+1
    low=[];high=[];rhs=[]
    ident=hashlib.sha256(json.dumps(raw,sort_keys=True).encode()).hexdigest()
    for b in range(1,c+1):
        F=cusp(b,n)
        low.extend([[int(f[i]) for f in F] for i in range(1,7)])
        high.extend([[int(f[i*q]) for f in F] for i in range(1,7)])
        path=f'{name}/cusp{b}.json'
        if (home/path).exists() and read(path)['id']==ident:
            z=read(path)['eta']
        else:
            Q=[F[i].mul_low(F[j],n) for i,j in m.P]
            den=lin(raw['s'],F)
            eta=lin(raw['u'],Q).mul_low(den.inverse_series_trunc(n),n)
            assert eta.mul_low(lin(raw['t'],F),n)==lin(raw['v'],Q)
            z=[int(eta[i]) for i in range(n)]
            put(path,dict(eta=z,id=ident))
        assert (c*z[0]+raw['degree'])%q==0
        rhs.extend([[(z[i*q]-z[i])%q] for i in range(1,7)])
        if b%4==0:note('series',name,b)
    L,H=mat(low)*m.C,mat(high)*m.C
    assert H==L*mat(m.source('T317.json'))
    Z=L-H
    assert Z.rank()==228
    sol=m.solve(m.left(Z),mat(rhs))
    assert Z*sol==mat(rhs)
    gamma=vec(m.C*sol)
    jets={}
    for b in range(1,c+1):
        e=po(read(f'{name}/cusp{b}.json')['eta'])+lin(gamma,cusp(b,n))
        assert (c*int(e[0])+raw['degree'])%q==0 and all(e[i]==e[i*q] for i in range(1,7))
        jets[b]=[int(e[i]) for i in range(n)]
    put(name+'/normalized.json',dict(correction=gamma,rank=Z.rank(),rows=Z.nrows(),jets=jets))
    note('PASS differential',name,raw['degree'],Z.nrows(),Z.rank())

if __name__=='__main__':
    for name in sys.argv[1:]:
        assert name in ('O64','Y55')
        run(name,expand)
