from forms79 import *
import symbols79 as symbols
from random import Random
from flint import fq_default_ctx
from functools import lru_cache
from hashlib import sha256
local=here.parent/'local79'
marks={r['D']:r for r in json.loads((local/'final_points.json').read_bytes())['points']}
lines=(local/'table317.txt').read_text().splitlines()
C=mat(read('basis.json')['C']);chosen=read('chosen.json')
dlogs={pow(zeta,i,q):i for i in range(p)}
def lg(t):return dlogs[pow(t,4,q)]
def calc(D,j,index,seed):
    v=list(map(int,lines[index-1].split()));assert v[0]==j and len(v)==19
    assert v[1:]==marks[D]['q_raw_in_K_order']
    if D==-4:A,B=1,0
    else:
        s=j*pow(1728-j,-1,q)%q;A,B=3*s%q,2*s%q
    t=-sum(-1 if (u:=pow(x**3+A*x+B,(q-1)//2,q))==q-1 else u for x in range(q))
    assert t==marks[D]['fiber']['traces'][0]
    d,_=symbols.orbit(t%p);K=fq_default_ctx(q,d,'z',fq_type='FQ_NMOD')
    match=[(P,F,U) for P,F,U,z in symbols.points(q,A,B,t,K,zeta,lg,Random(seed)) if list(z)==v[1:]]
    assert len(match)==1;P,F,(a,b,c)=match[0];h=b*pow(2,-1,p)%p
    assert (h*h-a*c)%p==nu
    def add(X,Y):
        x,y=X;u,w=Y;slope=(3*x*x+A)/(2*y) if X==Y else (w-y)/(u-x)
        z=slope*slope-x-u;return (z,slope*(x-z)-y),slope
    def ladder(X):
        m=[None,X];s=[None,K.zero()]
        for i in range(2,41):
            Y,u=add(m[-1],X);m.append(Y);s.append(s[-1]+u)
        assert m[39][0]==m[40][0] and m[39][1]==-m[40][1]
        k=-(s[39]+s[40])/p
        return m,[None]+[s[i]+i*k for i in range(1,40)]
    def pairing(X,Y):
        x,y=X;u,w=Y;m=X;r=K.one()
        for _ in range(2,p):
            m,k=add(m,X);r*=(w-y-k*(u-x))/(u-m[0])
        return r*(u-x)
    eps=-pairing(P,F)/pairing(F,P);assert eps**p==1 and eps!=1 and eps.frobenius()==eps
    z=[pow(int(eps),i,q) for i in range(p)];U,E=ladder(P);V,G=ladder(F)
    @lru_cache(None)
    def e(i,k):
        if i>39 or (i==0 and k>39):return -e(-i%p,-k%p)
        if not i:return G[k]
        if not k:return E[i]
        t=1 if k<=39 else -1;x,y=U[i];u,w=V[min(k,p-k)]
        return E[i]+t*G[min(k,p-k)]+(t*w-y)/(u-x)
    shells={r:[K.zero() for i in range(40)] for r,_ in chosen}
    for i in range(40):
        for k in range(0 if i else 1,p if i else 40):
            x=(-h*i-c*k)%p;y=(a*i+h*k)%p;m=symbols.phase(i*y-k*x);assert m
            val=e(i,k)
            for r,Y in shells.items():Y[m]+=2*val*(e((r*i+x)%p,(r*k+y)%p)+e((r*i-x)%p,(r*k-y)%p))
    e.cache_clear()
    vecs={r:[int(y) for y in X] for r,X in shells.items()}
    for r,Y in shells.items():assert all(y==v for y,v in zip(Y,vecs[r]))
    print('shell nonzero',D,{r:sum(bool(x) for x in Y) for r,Y in shells.items()},flush=True)
    raw=[sum(Y[i]*(z[w*i%p]+z[-w*i%p]) for i in range(1,40))%q for r,w in chosen for Y in [vecs[r]]]
    print('raw nonzero',D,sum(bool(x) for x in raw),raw[:5],flush=True)
    scale=31104 if D==-4 else 12*j
    return raw,vec(mat([raw])*C*pow(scale,-1,q))
def normalized(v):
    a=next(x for x in v if x);return [x*pow(a,-1,q)%q for x in v]
def main():
    centers=read('centers.json');out={}
    for D in (-11,-16,-67):
        r=marks[D];j=r['j_mod_q'];raw,tan=calc(D,j,r['row'],12000+j)
        assert (raw,tan)==calc(D,j,r['row'],27833+j)
        assert normalized(raw)==centers[str(D)]
        e=mat([tan]);assert e.rank()==1
        print('D j row tangent',D,j,r['row'],tan[:6],flush=True)
        out[str(D)]=dict(j=j,point=raw,tangent=tan,local_row=r['row'],indices=[12,14,16])
    write('tangents.json',out)
    write('stage_tangents.json',dict(stage='ordinary_tangents',discriminants=[-11,-16,-67],special_pending=-4,seeds=2,input_sha256={f:sha256((local/f).read_bytes()).hexdigest() for f in ['final_points.json','table317.txt']}))
    print('PASS four ordinary marked points and tangent rows',flush=True)
if __name__=='__main__':main()
