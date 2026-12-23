"""Small-column evaluation and independent cross-checks."""
from part import *
from join79 import trace_series, TERMS, center_log
from core import source, rows, solve, left, kernel, C, dot
TERMS[4]=[(4,1),(1,-1)]
def operator(r):
    A=mat(source('T2.json'));I=A**0
    return {2:A,4:A*A-3*I,12:(A*A-3*I)*mat(source('T3.json')),16:A**4-7*A*A+6*I}[r]
def allowed(r,D):
    d=-int(D)
    from math import gcd
    return not any((2*x+d%2*y)**2+d*y*y==4*r and gcd(x,y)==1 for x in range(-12,13) for y in range(10))
def evaluate(r):
    assert r in (2,4)
    n=34
    trace,degree,cm,inners={2:(-18,3,42,('-4','-8')),4:(-34,6,41,('-16',))}[r]
    assert c*n>2*m.mdeg+cm+2*degree
    name='O'+str(4*r)
    O=read(name+'/normalized.json')['jets']
    centers={b:read(f'normalized/cusp{b}.json')['jets'] for b in range(1,c+1)}
    F={}
    for b in centers:
        F[b]=[(O[str(b)][i]+sum(centers[b]['center'+D][i] for D in inners))%q for i in range(6*q+1)]
        assert (39*F[b][0]+cm)%q==0 and all(F[b][i*q]==F[b][i] for i in range(1,7))
    put(f'fixed{r}.json',F)
    Bs=list(range(1,c+1))
    fq={b:cusp(b,n) for b in Bs}
    Q=mat([z for b in Bs for z in rows([fq[b][i].mul_low(fq[b][j],n) for i,j in m.P],n).tolist()])
    l=left(Q)
    assert Q.rank()==759
    op=operator(r)
    assert sum(int(op[i,i]) for i in range(228))%q==trace%q
    # All 228 regular columns in one matrix, including the cyclic subtraction at 4.
    jets={b:rows(cusp(b,r*(n-1)+1),r*(n-1)+1)*C for b in Bs}
    for b in Bs:
        got=0*rows(fq[b],n)*C
        for t,sign in TERMS[r]:
            for a0 in range(1,t+1):
                if t%a0:continue
                e=t//a0; j=b*a0*pow(e,-1,79)%79;j=min(j,79-j)
                data=jets[j].tolist()
                got=got+sign*a0*mat([data[e*i//a0] if i%a0==0 else [0]*228 for i in range(n)])
        assert got==rows(fq[b],n)*C*op
    note('PASS 228 regular columns on 39 cusps',r)

    out={}
    for D,rec in source('tangents.json').items():
        if not allowed(r,D):continue
        z={}
        for b in Bs:
            im=trace_series(lambda j:centers[j]['center'+D],b,r,n)
            z[b]=[(F[b][i]-2*im[i])%q for i in range(n)]
            assert c*z[b][0]%q==(-cm+2*degree)%q
        M=mat([z0 for b in Bs for z0 in rows([f.mul_low(po(z[b]),n) for f in fq[b]],n).tolist()])
        red=solve(l,M)
        K=kernel(M-Q*red)
        y=rec['point']
        s=pow(next(x for x in y if x),-1,q)
        y=[x*s%q for x in y]
        y2=[y[i]*y[j]%q for i,j in m.P]
        e=vec(mat([y])*C)
        j=next(j for j,x in enumerate(e) if x)
        rho=rec['tangent'][j]*pow(m.p*e[j],-1,q)%q
        assert rho and [rho*m.p*x%q for x in e]==rec['tangent']
        den=vec(mat([y])*K)
        num=vec(mat([y2])*red*K)
        pivot=next(i for i,x in enumerate(den) if x)
        nu=rho*num[pivot]*pow(den[pivot],-1,q)%q
        assert all((rho*x-nu*t)%q==0 for x,t in zip(num,den,strict=True))
        w=mat([[z[pivot]] for z in K.tolist()])*pow(den[pivot],-1,q)
        assert M*w==Q*(red*w)
        out[D]=dict(nu=nu,rho=rho,kernel_dim=K.ncols(),den=vec(w),num=vec(red*w))
        note(D,r,nu,K.ncols())
        put(f'nu{r}_partial.json',out)
    assert len(out)=={2:5,4:6}[r]
    put(f'nu{r}.json',out)
if __name__=='__main__':
    m.setup(cubic=False,verify_base=False)
    for r in sys.argv[1:]:evaluate(int(r))
