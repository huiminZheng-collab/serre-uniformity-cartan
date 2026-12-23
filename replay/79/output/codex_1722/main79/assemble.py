"""Assemble 39 cusp series, then solve from reverse-ordered rows at each noncuspidal centre."""
from part import *
from join79 import trace_series, validate_regular_trace, center_log
from core import source, rows, solve, left, kernel, C, dot

def assemble():
    o64,y55=[read(t+'/normalized.json')['jets'] for t in ['O64','Y55']]
    centers={b:read(f'normalized/cusp{b}.json')['jets'] for b in range(1,40)}
    full={}
    for b in centers:
        transported=trace_series(lambda j:centers[j]['center-16'],b,2,3*q+1)
        f=[(o64[str(b)][i]+2*y55[str(b)][i]+u-centers[b]['center-4'][i])%q for i,u in enumerate(transported)]
        assert (39*f[0]+90)%q==0 and all(f[i]==f[i*q] for i in range(1,4))
        put(f'normalized16/cusp{b}.json',{'cusp':b,'F16':f,'terms':len(f)})
        full[b]=f
    put('stage_normalize16.json',{'stage':'F16_normalized_third_kind','complete':True,'cusp_fixed_multiplicity':2,'cusp_degree':78,'cm_degree':90,'fixed_degree':168})
    return centers,full

def evaluate():
    centers,F=assemble()
    m.setup(cubic=False,verify_base=False)
    n=33
    assert 39*n>2*m.mdeg+168+2*24
    for b in [1,2,39]:validate_regular_trace(cusp(b,n),b)
    Bs=list(range(39,0,-1))
    fq={b:cusp(b,n) for b in Bs}
    Q=mat([r for b in Bs for r in rows([fq[b][i].mul_low(fq[b][j],n) for i,j in m.P],n).tolist()])
    l=left(Q)
    assert Q.rank()==759
    out={}
    for D,rec in source('tangents.json').items():
        z={}
        for b in Bs:
            im=trace_series(lambda j:centers[j]['center'+D],b,16,n)
            z[b]=[(F[b][i]-2*im[i])%q for i in range(n)]
            assert c*z[b][0]%q==(-120+78)%q
        M=mat([r for b in Bs for r in rows([f.mul_low(po(z[b]),n) for f in fq[b]],n).tolist()])
        reduced=solve(l,M)
        K=kernel(M-Q*reduced)
        y=rec['point']
        s=pow(next(x for x in y if x),-1,q)
        y=[x*s%q for x in y]
        y2=[y[i]*y[j]%q for i,j in m.P]
        e=vec(mat([y])*C)
        j=next(j for j,x in enumerate(e) if x)
        rho=rec['tangent'][j]*pow(m.p*e[j],-1,q)%q
        assert rho and [rho*m.p*x%q for x in e]==rec['tangent']

        den=vec(mat([y])*K)
        num=vec(mat([y2])*reduced*K)
        pivot=next(i for i,x in enumerate(den) if x)
        nu=rho*num[pivot]*pow(den[pivot],-1,q)%q
        assert all((rho*x-nu*t)%q==0 for x,t in zip(num,den,strict=True))
        assert not ((M-Q*reduced)*K).rank()
        w=mat([[r[pivot]] for r in K.tolist()])*pow(den[pivot],-1,q)
        assert M*w==Q*(reduced*w)
        out[D]=dict(nu_16=nu,rho=rho,kernel_dim=K.ncols(),den=vec(w),num=vec(reduced*w),all_solutions_checked=True)
        note(D,'nu16',nu,'dim',K.ncols())
        put('nu16_partial.json',out)
    assert len(out)==7
    put('nu16.json',out)
    note('PASS',len(out),'centres')
if __name__=='__main__':evaluate()
