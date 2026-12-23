"""Construct raw differentials via simultaneous residue interpolation with the degree-one theta Wronskian."""
import core as m
from core import *
from flint import fq_default_ctx,fmpz_mod_poly_ctx
F=fq_default_ctx(q,2,'s',modulus=fmpz_mod_poly_ctx(q)([-2,0,1]),fq_type='FQ_NMOD')
assert F.gen()**2==2
def key(r):return tuple(tuple(map(int,v.to_list())) for v in r)
def bar(r):return [v.frobenius() for v in r]
def norm(r):
    v=next(z for z in r if z!=0)
    return [z/v for z in r]
def rrow(v):return norm([F(x) for x in v])
class Point:
    def __init__(self,r,name):
        self.r=r;self.h=next(i for i,v in enumerate(r) if v!=0)
        self.name=name
        assert r[self.h]==1
        self.d=1 if r==bar(r) else 2
        self.v2=[r[i]*r[j] for i,j in m.P]
        self.v3=[r[i]*self.v2[j] for i,j in m.T]
    def ev(self,v):
        L=list(zip(*(z.to_list() for z in v)))
        return [list(map(int,t)) for t in L[:self.d]]
def points():
    H=[]; seen=set()
    def include(r,name):
        k,j=key(r),key(bar(r))
        assert k not in seen and j not in seen,name
        H.append(Point(r,name));seen.update([k,j])
    def single(v,name):include(rrow(v),name)
    y=read('tangents.json')
    for d in ['-7','-11','-43']:single(y[d]['point'],d)
    for j,v in get(wave/'logs'/'inners.json')['-31']:single(v,'31')
    for d in (8,20):
        rows=data(f'../packet25/coords{d}.json')['rows']
        for a in rows:
            r=rrow(a['P'])
            if d==8 and key(r)>key(bar(r)):continue
            assert key(r)!=key(bar(r))
            include(r,str(d))
    for x in data('../packet13/coords13.json'):
        r=rrow(x['coord'])
        assert (x['D']==-51)==(r==bar(r))
        include(r,str(-x['D']))
    S={x:sum(t.d for t in H if t.name==x) for x in set(t.name for t in H)}
    assert S=={'-7':1,'-11':1,'-43':1,'31':3,'8':36,'20':76,'51':2,'52':76},S
    assert len(seen)==196
    assert not any(key(rrow(y[d]['point'])) in seen for d in ('-28','-163'))
    say('supports',sorted(S.items()),'distinct',len(seen))
    return H
weights={'2':{'-7':2,'8':1},'5':{'20':1,'-11':2},'13':{'52':1,'51':2,'-43':2},'rem':{'20':-1,'31':2}}
degrees={'2':38,'5':78,'13':82,'rem':-70,'20':164}
# F20=T2 F5 - packet5 +2 Y31. T2 F5 has raw poles of total weight 234.
def solve_mer(P,seed):
    rr=sum(pt.d for pt in P)
    L=kernel(mat([row for z in P for row in z.ev(z.r)]))
    say('vanishing space',L.ncols())
    rng=Random(seed)
    def draw():return vec(L*mat([[rng.randrange(q)] for _ in range(L.ncols())]))
    for j in range(25):
        s,t=draw(),draw()
        if not all(dot(s,a) for a in A):continue
        sf=lin(s,m.W);tf=lin(t,m.W)
        def wr(h):
            theta=lambda f:f.derivative()*po([0,1])
            w=theta(sf).mul_low(h,N)-sf.mul_low(theta(h),N)
            a=vec(solve(m.R3,cols([w],N)))
            assert lin(a,m.V)==w
            return a
        wrs={i:wr(m.W[i]) for i in {pt.h for pt in P}}
        dh=[sum((int(x)*z for x,z in zip(wrs[pt.h],pt.v3) if x),F.zero()) for pt in P]
        if not all(z!=0 for z in dh):continue
        K=kernel(cols([tf.mul_low(b,N) for b in m.U]+[(-sf).mul_low(b,N) for b in m.U],N))
        say('base kernel',K.ncols(),228+rr)
        if K.ncols()==228+rr:break
        if j>=3:raise ArithmeticError('extra base point')
    else:raise ArithmeticError('no denominator')
    U=mat(K.tolist()[:648])
    ev=[row for z,d in zip(P,dh) for row in z.ev([x/d for x in z.v2])]
    ev+=[[(a[i]*a[j]*pow(dot(s,a),-1,q))%q for i,j in m.P] for a in A]
    E=mat(ev)*U
    assert E.rank()==rr+35,(E.rank(),rr)
    rhs=[]
    for name,w in weights.items():
        u=[int(z) for pt in P for z in [w.get(pt.name,0)]+[0]*(pt.d-1)]
        assert sum(u[i] for i in range(len(u)))==sum(w.get(t.name,0) for t in P)
        assert sum(t.d*w.get(t.name,0) for t in P)==degrees[name]
        rhs.append(u+[(-degrees[name]*pow(36,-1,q))%q]*36)
    b=mat(rhs).transpose()
    I=piv(E)
    M=mat([[v[i] for i in I] for v in E.tolist()])
    z=solve(left(M),b);assert M*z==b
    uv=mat([[v[i] for i in I] for v in K.tolist()])*z
    out={}
    for key,(a,d) in zip(weights,zip(table(uv.transpose()),degrees.values())):
        assert tf.mul_low(lin(a[:648],m.U),N)==sf.mul_low(lin(a[648:],m.U),N)
        out[key]=a[:648]
    say('residue rank',E.rank(),'for',list(out))
    return dict(s=s,t=t,co=out,degree=rr)
if __name__=='__main__':
    m.setup()
    H=points()
    v=solve_mer(H,int(sys.argv[1]) if len(sys.argv)>1 else 73293)
    put(sys.argv[2] if len(sys.argv)>2 else 'raw.json',v)
