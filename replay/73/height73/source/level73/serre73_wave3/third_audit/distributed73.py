"""Separate 36-cusp direct trace of already normalized source differentials.
Uses only 481 coefficients per cusp once eta_correction has been produced.
All 15 values obtained without applying any Hecke matrix to the correction.
"""
from source73 import *
from math import gcd
N=25
L=20*(N-1)+1
def evaluate():
    P=load('pairs.json');H=load('eta_raw.json')
    X=load('eta_correction.json')
    images=load('image_results.json')
    F={};Q={};source={}
    for b in range(1,c+1):
        f=get(b,L)
        Q[b]=[f[i].mul_low(f[j],L) for i,j in P]
        F[b]=[w.truncate(N) for w in f]
        source[b]={}
        for D,t in H.items():
            den=lin(t['s'],f)
            eta=lin(t['u'],Q[b]).mul_low(den.inverse_series_trunc(L),L)
            assert eta.mul_low(lin(t['t'],f),L)==lin(t['v'],Q[b])
            eta+=lin(vec(C*mat([X[D]]).transpose()),f)
            assert eta[1]==eta[q] and (int(eta[0])*36+1)%q==0
            source[b][D]=list(map(int,eta.coeffs()))+[0]*(L-eta.length())
    note('source certificates at all cusps')
    F0=mat(sum([rows(F[b],N).tolist() for b in range(1,c+1)],[]))
    Q0=mat(sum([rows(Q[b],N).tolist() for b in range(1,c+1)],[]))
    assert F0.rank()==228
    I=piv(Q0.transpose())
    assert len(I)==648
    inv=pick(Q0.tolist(),I).inv()
    note('2M rank',len(I))
    out={}
    def jet(b,D,n):
        r=[0]*N
        for a in range(1,n+1):
            if n%a:continue
            e=n//a
            j=b*a*pow(e,-1,p)%p
            src=source[min(p-j,j)][D]
            for t in range(N):
                # Inclusion-exclusion on the physical Tate kernel: remove nonprimitive triples (a,translation,e).
                if t%a==0:r[t]+=a*src[t*e//a]
                if a%2==e%2==0 and (2*t)%a==0:r[t]-=(a//2)*src[t*e//a]
        assert (r[0]*36+degree[n])%q==0
        return po([z%q for z in r])
    for D,y in all_y.items():
        r=y['point']
        v=[r[i]*r[j]%q for i,j in P]
        result=[]
        for n in y['indices']:
            # Solve with the last d+18 basis elements, independent of lambda from transport.py.
            d=degree[n]+18
            R=[]
            for b in range(1,c+1):
                k=jet(b,D,n)
                R+=rows([f.mul_low(k,N) for f in F[b][-d:]],N).tolist()
            U=mat(R)
            coeff=inv*pick(R,I)
            V=kernel(U-Q0*coeff)
            e=vec(mat([r[-d:]])*V)
            i=next(t for t,z in enumerate(e) if z)
            x=mat([[a[i]] for a in V.tolist()])*pow(e[i],-1,q)
            assert dot(vec(x),r[-d:])==1
            a=coeff*x
            assert Q0*a==U*x
            w=dot(vec(a),v)*images[D]['rho']%q
            result.append(w)
            out[D+':'+str(n)]=dict(x=vec(x),u=vec(a),kdim=V.ncols(),w=w)
        note(D,result)
        assert result==images[D]['image']
    save('distributed_cert.json',out)
    note('PASS 15 images. Checks at 36 x 25 cuspidal coefficients')
if __name__=='__main__':evaluate()
