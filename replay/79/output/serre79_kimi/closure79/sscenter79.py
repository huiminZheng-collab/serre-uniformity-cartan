from points79 import *
import symbols79 as symbols
from flint import nmod_poly
from functools import lru_cache
from math import comb
local=root.parent/'local79'
marks={r['D']:r for r in read(local/'final_points.json')['points']}
table=(local/'table317.txt').read_text().splitlines()
dlogs={pow(10,i,q):i for i in range(p)};N=q+1;g=228
H={-8:[-8000,1],-19:[884736,1],-163:[262537412640768000,1]}
@lru_cache(None)
def phi():return read(root/'phi.json')
def lg(t):return dlogs[pow(t,4,q)]
def weights(D,j):
    P=nmod_poly(H[D],q*q);h=int(P(j));assert h%q==0
    u=(j-h*pow(int(P.derivative()(j)),-1,q*q))%(q*q);assert P(u)==0
    f=nmod_poly([int(nmod_poly(r,q*q)(u)) for r in phi()],q*q);g=f(nmod_poly([u,1],q*q))
    assert g[N]==1 and all(int(g[i])%q==0 for i in range(N))
    w=[int(g[q-i])//q for i in range(N)];assert w[-1]!=0
    assert all(int(g[i])==sum(int(f[k])*comb(k,i)*pow(u,k-i,q*q) for k in range(i,N+1))%(q*q) for i in range(N+1))
    return u,w
def evaluate(j,index,seed):
    data=list(map(int,table[index-1].split()));assert data[0]==j and len(data)==19
    K=fq_default_ctx(q,4,'z',fq_type='FQ_NMOD');R=fq_default_poly_ctx(K)
    s=j*pow(1728-j,-1,q)%q;A,B=3*s%q,2*s%q
    assert sum(-1 if (v:=pow(x**3+A*x+B,(q-1)//2,q))==q-1 else v for x in range(q))==0
    match=[(P,F,U) for P,F,U,z in symbols.points(q,A,B,0,K,10,lg,Random(seed)) if list(z)==data[1:]]
    assert len(match)==1;P,F,(a,b,c)=match[0];h=b*pow(2,-1,p)%p;assert (h*h-a*c)%p==nu
    eps=-prime_function(P,F,K(A))/prime_function(F,P,K(A));assert eps**p==1 and eps!=1 and eps.frobenius()==eps
    ch=[pow(int(eps),i,q) for i in range(p)];Z=R([j,1]);k=Z.mul_low((Z-1728).inverse_series_trunc(N),N)
    U,E=lift(R,-3*k,-2*k,P,N);V,G=lift(R,-3*k,-2*k,F,N)
    @lru_cache(None)
    def term(i,k):
        if i>39 or (i==0 and k>39):return -term(-i%p,-k%p)
        if not i:return G[k]
        if not k:return E[i]
        t=1 if k<=39 else -1;x,y=U[i];u,w=V[min(k,p-k)]
        return E[i]+t*G[min(k,p-k)]+(t*w-y).mul_low((u-x).inverse_series_trunc(N),N)
    shells={r:[R([]) for _ in range(40)] for r,_ in chosen}
    for i in range(40):
        for k in range(0 if i else 1,p if i else 40):
            x=(-h*i-c*k)%p;y=(a*i+h*k)%p;m=symbols.phase(i*y-k*x);assert m
            v=term(i,k)
            for r,Y in shells.items():Y[m]+=v.mul_low(term((r*i+x)%p,(r*k+y)%p)+term((r*i-x)%p,(r*k-y)%p),N)
    term.cache_clear();conv={}
    for r,Zs in shells.items():
        conv[r]=[]
        for f in Zs:
            coeff=[int(v) for v in f.coeffs()];assert R(coeff)==f;conv[r].append(nmod_poly(coeff,q))
    raw=[sum((conv[r][m]*(2*(ch[w*m%p]+ch[-w*m%p])%q) for m in range(1,40)),nmod_poly([],q)) for r,w in chosen]
    inv=nmod_poly([12*j,12],q).inverse_series_trunc(N)
    out=[y.mul_low(inv,N) for y in raw]
    return [int(y[0]) for y in raw],out
def main(D):
    tic=monotonic();j=marks[D]['j_mod_q'];u,w=weights(D,j)
    point,X=evaluate(j,marks[D]['row'],177399+j)
    M=nmod_mat([[int(f[i]) for f in X] for i in range(N)],q)*nmod_mat(basis,q)
    a=[int(M[0,i]) for i in range(g)];K=nmod_mat(read(root/'T317.json'),q)
    car=[int(M[q-1,i]) for i in range(g)]
    assert nmod_mat([a],q)*K==nmod_mat([car],q)
    v=list(map(int,(nmod_mat([w],q)*M).entries()))
    result=dict(D=D,j=j,lift=u,point=point,tangent=a,log=v,cartier=car,weights=w)
    save(f'ss{-D}.json',result)
    print('D j last weight tangent log',D,j,w[-1],a[:5],v[:5],'seconds',round(monotonic()-tic,2),flush=True)
if __name__=='__main__':
    for D in (map(int,sys.argv[1:]) if len(sys.argv)>1 else [-8,-19,-163]):main(D)
    save('stage_sscenters.json',dict(stage='supersingular_centers',discriminants=[-8,-19,-163],terms=N,last_weights_nonzero=True))
    print('PASS three supersingular centers',flush=True)
