"""Five centre contributions. Four supersingular lifts from the fully marked first wave.
Direct shell summation over one representative of each sign pair. No orbit trace shortcut.
"""
from points import *
sys.path.insert(0,str(base))
import symbols
from flint import nmod_poly
from functools import lru_cache
from math import comb
hist=root.parent.parent/'serre73_wave1'
marks=read(hist/'matched293.json')
table=(hist/'table293.txt').read_text().splitlines()
tang=read(base/'tangents.json')
pack=read(root.parent/'divisors'/'packets.json')
tests=read(base/'one_test.json')
dlogs={pow(16,i,q):i for i in range(p)}
N=q+1
@lru_cache(None)
def phi():return read(root/'phi.json')
def dot(v,w):return sum(a*b for a,b in zip(v,w))%q
def lg(t):return dlogs[pow(t,4,q)]
def evaluate(j,index,seed):
    data=list(map(int,table[index-1].split()))
    assert data[0]==j
    K=fq_default_ctx(q,4,'z',fq_type='FQ_NMOD')
    R=fq_default_poly_ctx(K)
    s=j*pow(1728-j,-1,q)%q
    A,B=3*s%q,2*s%q
    assert sum(1 if v==1 else -1 if v==q-1 else 0 for v in (pow(x**3+A*x+B,146,q) for x in range(q)))==0
    match=[(P,F,U) for P,F,U,z in symbols.points(q,A,B,0,K,16,lg,Random(seed)) if list(z)==data[1:]]
    assert len(match)==1
    P,F,(a,b,c)=match[0]
    h=b*pow(2,-1,p)%p
    assert (h*h-a*c)%p==5
    eps=-prime_function(P,F,K(A))/prime_function(F,P,K(A))
    assert eps**p==1 and eps!=1 and eps.frobenius()==eps
    ch=[pow(int(eps),i,q) for i in range(p)]
    Z=R([j,1]);k=Z.mul_low((Z-1728).inverse_series_trunc(N),N)
    U,E=lift(R,-3*k,-2*k,P,N)
    V,G=lift(R,-3*k,-2*k,F,N)
    @lru_cache(None)
    def term(i,k):
        if i>36 or (i==0 and k>36):return -term(-i%p,-k%p)
        if not i:return G[k]
        if not k:return E[i]
        t=1 if k<=36 else -1
        x,y=U[i];u,w=V[min(k,p-k)]
        return E[i]+t*G[min(k,p-k)]+(t*w-y).mul_low((u-x).inverse_series_trunc(N),N)
    shells={r:[R([]) for _ in range(37)] for r,_ in chosen}
    for i in range(37):
        for k in range(0 if i else 1,p if i else 37):
            x=(-h*i-c*k)%p;y=(a*i+h*k)%p
            m=symbols.phase(i*y-k*x)
            assert m
            v=term(i,k)
            for r,Y in shells.items():
                Y[m]+=v.mul_low(term((r*i+x)%p,(r*k+y)%p)+term((r*i-x)%p,(r*k-y)%p),N)
    term.cache_clear()
    conv={}
    for r,Zs in shells.items():
        conv[r]=[]
        for f in Zs:
            coeff=[int(v) for v in f.coeffs()]
            assert R(coeff)==f
            conv[r].append(nmod_poly(coeff,q))
    out=[]
    inv=nmod_poly([12*j,12],q).inverse_series_trunc(N)
    for r,w in chosen:
        y=sum((conv[r][m]*(2*(ch[w*m%p]+ch[-w*m%p])%q) for m in range(1,37)),nmod_poly([],q))
        out.append(y.mul_low(inv,N))
    return out
def main(D):
    tic=monotonic()
    j=marks[D]['j']
    assert j==tang[D]['j']
    if D=='-43':
        v=read(root/'logs'/'-43_61.json')['log']
    else:
        rec,=pack[D]
        assert rec['j']==[j,0]
        u=rec['lift'][0]
        assert u%q==j
        f=nmod_poly([int(nmod_poly(r,q*q)(u)) for r in phi()],q*q)
        g=f(nmod_poly([u,1],q*q))
        assert g[N]==1 and all(int(g[i])%q==0 for i in range(N))
        weights=[int(g[q-i])//q for i in range(N)]
        assert weights[-1]!=0
        # Check the full Taylor shift without polynomial composition.
        assert all(int(g[i])==sum(int(f[k])*comb(k,i)*pow(u,k-i,q*q) for k in range(i,N+1))%(q*q) for i in range(N+1))
        X=evaluate(j,marks[D]['row'],177399+j)
        M=nmod_mat([[int(f[i]) for f in X] for i in range(N)],q)*nmod_mat(basis,q)
        a=[int(M[0,i]) for i in range(193)]
        assert a==tang[D]['tangent']
        assert nmod_mat([a],q)*nmod_mat(read(base/'T293.json'),q)==nmod_mat([[M[q-1,i] for i in range(193)]],q)
        v=list(map(int,(nmod_mat([weights],q)*M).entries()))
        (root/f'ss{-int(D)}.json').write_text(json.dumps(dict(j=j,lift=u,tangent=a,log=v,weights=weights)))
    print('D j',D,j,'v',v[:5],'center scalar',dot(tests[D]['Rcenter'],v),'seconds',round(monotonic()-tic,3),flush=True)
if __name__=='__main__':
    for D in (sys.argv[1:] or list(marks)):main(D)
