"""Combine at cusp level, BEFORE pole-clearing. Independent of fixed nu.json/five.json and image_results.json.
Proof of analytic normalization still assumes the residual geometry and existing packets.
"""
from source73 import *
N=34
assert N*36>840+3*78+76+6+36
def sources():
    raw=load('../fixed/raw.json')
    H=load('eta_raw.json')
    for a,v in raw['co'].items():H[a]={'s':raw['s'],'u':v}
    P=load('pairs.json')
    assert P==load('../fixed/powers.json')[0]
    I=[];low=[];high=[];R=[]
    Y={};rows2=[]
    for b in range(1,37):
        # Use 36 x 6 rows and the i=7 row at cusp 36 instead of 11, plus 8 at large cusps as a check.
        k=8 if b in (11,28,29,36) else 6
        n=k*q+1
        F=get(b,n)
        assert [int(f[0]) for f in F]==A[b-1]
        B=[F[i].mul_low(F[j],n) for i,j in P]
        I.extend([(b,i) for i in range(1,k+1)])
        rows2.extend(rows(B,N).tolist())
        low+=table(jets(F,range(1,k+1)))
        high+=table(jets(F,[q*i for i in range(1,k+1)]))
        W={name:lin(v['u'],B).mul_low(lin(v['s'],F).inverse_series_trunc(n),n) for name,v in H.items()}
        R.extend([[(int(f[i*q])-int(f[i]))%q for f in W.values()] for i in range(1,k+1)])
        Y[b]=([f.truncate(20*N+1) for f in F],{name:f.truncate(20*N+1) for name,f in W.items()})
    low=mat(low)*C;high=mat(high)*C
    assert high==low*mat(read('T293.json'))
    Z=low-high
    Z0=Z.tolist()
    U=sorted(range(len(I)),key=lambda j:(I[j][0]==11,-I[j][1],-I[j][0]))
    pivots=piv(pick(Z0,U).transpose())
    indices=[U[j] for j in pivots]
    assert len(indices)==193
    x=pick(Z0,indices).solve(pick(R,indices))
    assert Z*x==mat(R)
    note('Cartier rows',len(I),'independent',len(indices),'used 11?',any(I[j][0]==11 for j in indices))
    corrections=dict(zip(H,table((C*x).transpose())))
    for b in Y:
        F,W=Y[b]
        for k in W:
            W[k]+=lin(corrections[k],F)
            assert W[k][1]==W[k][q] and W[k][2]==W[k][2*q]
    return Y,mat(rows2),P
def run():
    Y,Q0,P=sources()
    L=piv(Q0.transpose())
    R=pick(Q0.tolist(),L).inv()
    assert len(L)==648
    def trace(b,k,n):
        A=[0]*N
        for a in range(1,n+1):
            if n%a:continue
            e=n//a
            j=b*a*pow(e,-1,p)%p
            v=Y[min(j,p-j)][1][k]
            for i in range(N):
                if i%a==0:A[i]+=a*int(v[e*i//a])
                if a%2==e%2==0 and (2*i)%a==0:A[i]-=(a//2)*int(v[e*i//a])
        return po(A)
    # Independent packet contractions from wave 2 rows. No first-wave or matrix reconstruction here.
    e8=load('../packet25/log8.json')['v']
    e20=load('../packet25/log20.json')['v']
    e13=load('../packet13/sums13.json')
    pkt={'2':e8['O'],'5':[sum(v)%q for v in zip(e20['O'],e20['Y'])],
         '13':[(a+b+2*c)%q for a,b,c in zip(e13['Y-52'],e13['O-52'],e13['Y-51'])]}
    H0=aux('residual.json')
    scale=load('scale_checked.json')
    out={};cert={}
    for D,z in all_y.items():
        y=z['point'];y2=[y[i]*y[j]%q for i,j in P]
        rho=scale[D]['ratios'][0]
        weights=tests[D]['coeff']
        raw=[]
        for n,tr in zip(z['indices'],tests[D]['trace']):
            M=[]
            for b in Y:
                F,W=Y[b]
                fixed=trace(b,'5',2)+W['rem'] if n==20 else W[str(n)]
                T=(fixed-2*trace(b,D,n)).truncate(N)
                assert (36*int(T[0])-2*tr)%q==0
                M.extend(rows([f.mul_low(T,N) for f in F],N).tolist())
            Z=R*pick(M,L)
            V=mat(M)
            K=kernel(V-Q0*Z)
            e=vec(mat([y])*K)
            i=next(i for i in range(len(e)-1,-1,-1) if e[i])
            w=mat([[v[i]] for v in K.tolist()])*pow(e[i],-1,q)
            assert dot(vec(w),y)==1 and V*w==Q0*(Z*w)
            val=dot(vec(Z*w),y2)*rho%q
            cert[D+':'+str(n)]=dict(lambda_coeff=vec(w),num=vec(Z*w),dim=K.ncols(),value=val)
            raw.append(val)
        nu=dot(raw,weights)
        assert dot(weights,z['Q'])==0
        assert sum(a*b for a,b in zip(weights,tests[D]['trace']))==0
        hz=(H0[D]['k']+sum(dot(row,pkt[n]) for n,row in H0[D]['packet_rows'].items()))%q
        r=(nu-hz)%q
        assert r
        note(D,'nu',raw,'total',nu,'height',hz,'L',r)
        out[D]=dict(nu=raw,nuZ=nu,HZ=hz,LZ=r)
    save('joined_cert.json',cert)
    save('joined73.json',out)
    note('PASS')
if __name__=='__main__':run()
