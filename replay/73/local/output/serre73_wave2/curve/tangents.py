"""Match the original 17 symbols in two fresh bases; evaluate the five tangent rows."""
from forms import *
import symbols
from random import Random
from flint import fq_default_ctx
from functools import lru_cache
root=here.parent
hist=root.parent/'serre73_wave1'
marks=json.loads((hist/'matched293.json').read_bytes())
lines=(hist/'table293.txt').read_text().splitlines()
C=mat(read('basis.json')['C'])
chosen=read('chosen.json')
dlogs={pow(zeta,i,q):i for i in range(p)}
def lg(t):return dlogs[pow(t,4,q)]
def calc(j,index,seed):
    v=list(map(int,lines[index-1].split()))
    assert v[0]==j
    s=j*pow(1728-j,-1,q)%q
    A,B=3*s%q,2*s%q
    t=-sum(1 if y==1 else 0 if y==0 else -1 for y in (pow(x**3+A*x+B,146,q) for x in range(q)))
    d,_=symbols.orbit(t%p)
    K=fq_default_ctx(q,d,'z',fq_type='FQ_NMOD')
    match=[(P,F,U) for P,F,U,z in symbols.points(q,A,B,t,K,zeta,lg,Random(seed)) if list(z)==v[1:]]
    assert len(match)==1
    P,F,(a,b,c)=match[0]
    h=b*pow(2,-1,p)%p
    assert (h*h-a*c)%p==nu
    def add(X,Y):
        x,y=X;u,w=Y
        slope=(3*x*x+A)/(2*y) if X==Y else (w-y)/(u-x)
        z=slope*slope-x-u
        return (z,slope*(x-z)-y),slope
    def ladder(X):
        m=[None,X];s=[None,K.zero()]
        for i in range(2,38):
            Y,u=add(m[-1],X)
            m.append(Y);s.append(s[-1]+u)
        assert m[36][0]==m[37][0] and m[36][1]==-m[37][1]
        k=-(s[36]+s[37])/73
        return m,[None]+[s[i]+i*k for i in range(1,37)]
    def pairing(X,Y):
        x,y=X;u,w=Y
        m=X
        r=K.one()
        for _ in range(2,p):
            m,k=add(m,X)
            r*=(w-y-k*(u-x))/(u-m[0])
        return r*(u-x)
    eps=-pairing(P,F)/pairing(F,P)
    assert eps**p==1 and eps!=1 and eps.frobenius()==eps
    z=[pow(int(eps),i,q) for i in range(p)]
    U,E=ladder(P);V,G=ladder(F)
    @lru_cache(None)
    def e(i,k):
        if i>36 or (i==0 and k>36):return -e(-i%p,-k%p)
        if not i:return G[k]
        if not k:return E[i]
        t=1 if k<=36 else -1
        x,y=U[i];u,w=V[min(k,p-k)]
        return E[i]+t*G[min(k,p-k)]+(t*w-y)/(u-x)
    shells={r:[K.zero() for i in range(37)] for r,_ in chosen}
    for i in range(37):
        for k in range(0 if i else 1,p if i else 37):
            x=(-h*i-c*k)%p;y=(a*i+h*k)%p
            m=symbols.phase(i*y-k*x)
            assert m
            v=e(i,k)
            for r,Y in shells.items():
                Y[m]+=2*v*(e((r*i+x)%p,(r*k+y)%p)+e((r*i-x)%p,(r*k-y)%p))
    e.cache_clear()
    vecs={r:[int(y) for y in X] for r,X in shells.items()}
    for r,Y in shells.items():assert all(y==v for y,v in zip(Y,vecs[r]))
    raw=[sum(vecs[r][i]*(z[w*i%p]+z[-w*i%p]) for i in range(1,37))%q for r,w in chosen]
    return raw,vec(mat([raw])*C*pow(12*j,-1,q))
def main():
    beta=mat(json.loads((root/'height'/'beta.json').read_bytes()))
    S=json.loads((hist/'rank'/'span73.json').read_bytes())['T']
    A=mat(read('T5.json'));I=A**0
    def rowop(e,n):
        M=e
        v=[e.entries()]
        for _ in range(1,g):
            M=M*A;v.append(M.entries())
        return mat([S[str(n)]])*mat(v)
    out={}
    for D,r in marks.items():
        j=r['j']
        if D=='-43':
            f=json.loads((root/'logs'/'logs'/'-43_61.json').read_bytes())
            tan=f['tan']
            raw=json.loads((root/'logs'/'centers.json').read_bytes())[D]
        else:
            raw,tan=calc(j,r['row'],12000+j)
            assert (raw,tan)==calc(j,r['row'],27833+j)
        e=mat([tan])
        assert e.rank()==1
        trip=(5,13,20) if D=='-7' else (2,13,20) if D=='-11' else (2,5,20)
        trace={2:-16,5:-33,13:-27,20:-46}
        Q=[]
        for n in trip:
            v=rowop(e,n)
            if n==20:v-=e*A
            Q.append(int((e*beta*v.transpose())[0,0]))
        assert mat([[trace[n]%q for n in trip],Q]).rank()==2
        print('D j indices Q',D,j,trip,Q,'rank(t,Q)=2',flush=True)
        out[D]=dict(j=j,point=raw,tangent=tan,indices=trip,Q=Q)
    assert len(out)==5
    write('tangents.json',out)
    print('PASS five tangent rows, nondegeneracy of the quadratic terms only')
if __name__=='__main__':main()
