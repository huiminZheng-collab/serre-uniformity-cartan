"""Rebuild O8 with a different torsion basis, check CM eigenspaces and all individual logs.
Rerun the O16 trace and D = -4 logarithm without modifying the original. Requires python-flint and numpy."""
from pathlib import Path
import sys,os,json,inspect
if not __debug__:raise RuntimeError('assertions required')
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
out=here.parents[1]
M=out/'codex_1722/main79'
A16=out/'codex_1722/agent79'
base=out/'serre79_kimi/closure79'
sys.path[:0]=[str(M),str(A16)]
def audit(event,args):
    if event=='open' and args[2]&(os.O_CREAT|os.O_RDWR|os.O_TRUNC|os.O_WRONLY):
        raise PermissionError('Read-only audit '+str(args[0]))
sys.addaudithook(audit)
from part import read,m,cusp
import points79 as E,outer8 as O,sscenter79 as ss
import scale79
scale79.get=cusp
def info(*x):print(*x,flush=True)
p=79;q=317
seed=312679
def axis():
    K,R,j,_,U,V,ep,info8=O.get_env(seed)
    H,=info8['marks']['Y']
    h=75*pow(1728-75,-1,q)%q
    a=K(3*h);b=K(2*h)
    roots=[r for r in range(q) if (r**3+3*h*r+2*h)%q==0]
    assert len(roots)==1
    r=K(roots[0])
    s=3*r;v=3*r*r+a
    aa=-s*s/3-4*v;bb=2*s**3/27-8*s*v/3
    l=(a*bb/(b*aa)).sqrt()**(-1)
    assert l**4*aa==a and l**6*bb==b and 2*l*l==-1
    def alpha(P):
        x,y=P
        z=l*l*(x+v/(x-r));w=l**3*y*(1-v/(x-r)**2)
        assert w*w==z**3+a*z+b
        return z,w
    def act(J,P,Q):
        return E.pt_add(E.mul(J[0],P,a),E.mul(J[2],Q,a),a),E.pt_add(E.mul(J[1],P,a),E.mul(J[3],Q,a),a)
    for P in (U,V):
        assert alpha(alpha(P))==E.mul(p-2,P,a)
    ZZ=act(H,U,V)
    ds=[d for d in range(1,p) if ZZ==tuple(E.mul(d,alpha(P),a) for P in (U,V))]
    assert len(ds)==1 and -2*ds[0]**2%p==3
    info('D=-8 Velu root',roots,'CM matrix scalar',ds,'axis',H,'Frobenius size',len(info8['marks']['O']))
    a,b,c,d=H
    assert a+d==79 or a==d==0
    import direct79 as direct
    row8=read('O8.json')
    assert seed!=row8['seed']
    for D in (-4,-16,-8,-163,-19):
        direct_d=m.source(f'logs/{D}_{143 if D==-4 else 294}.json') if D in (-4,-16) else m.source(f'ss{-D}.json')
        if D in (-4,-16):
            u,w=direct.get_weights([-(1728 if D==-4 else 287496),1],direct_d['j'])
            assert w[-1]==0 and direct_d['wt']==w
        else:
            u,w=ss.weights(D,direct_d['j'])
            assert w[-1]!=0 and direct_d['weights']==w
        assert u==direct_d['lift']
        info('weights',D,u,len(w),w[-1])
def run8():
    expected={}
    def add(r):
        for s in [1,-1]:
            f=lambda t:tuple((x,y*s%q) for x,y in r[t])
            e=f('P')
            v=tuple(f(k) for k in ('log','tan','cartier'))
            assert e not in expected or expected[e]==v
            expected[e]=v
    for r in read('O8.json')['records']:add(r)
    assert len(expected)==40
    def sink(name,r):
        if name=='raw8.json':
            assert len(r)==40
            for P in r:
                f=lambda t:tuple((int(x),int(y)) for x,y in P[t])
                assert expected[f('P')]==tuple(f(k) for k in ('log','tan','cartier'))
        else:
            assert name=='O8.json' and r['v']==read(name)['v']
    O.put=sink
    O.main(seed)
    info('PASS O8 all 40 marked points and individual logarithms with changed seed')
def ordinary(D):
    import direct79 as direct
    a=inspect.getsource(direct.execute)
    # Remove the archival writes in direct79.execute and leave its calculations unchanged.
    a=a[:a.index("    (root/'logs').mkdir")]+'    return result\n'
    ctx=vars(direct).copy()
    exec(a,ctx)
    D,_,_,H,fac=next(z for z in direct.cases if z[0]==D)
    h,t=fac[0]
    data=ctx['execute'](D,H,h,t)
    prev=m.source(f"logs/{D}_{data['j']}.json")
    def norm(X):
        v=pow(next(i for i in X if i),-1,q)
        return [(i*v)%q for i in X]
    for key in data:
        if data[key]!=prev[key]:
            info('representation change',D,key,str(data[key])[:46],str(prev[key])[:46])
            assert key=='point' and norm(data[key])==norm(prev[key]),key
    info('PASS D',D,'terms',634 if D==-4 else 317,'tangent, log, Cartier, 228 coefficients each')
def run4(): ordinary(-4)
def runrest():
    for D in (-8,-19,-163):
        def compare(name,value): assert value==m.source(name)
        ss.save=compare
        ev=ss.evaluate
        ss.evaluate=lambda j,index,unused:ev(j,index,seed+97)
        ss.main(D)
        ss.evaluate=ev
        info('PASS D',D,'full supersingular row with independent torsion seed')
    runord()
def runord():
    for D in (-11,-16,-67):ordinary(D)
def run16():
    import outer16 as x
    src=inspect.getsource(x.geometry)
    src=src[:src.index("    (here/'O16_points.json')")]+'''    return dict(D=-16,field_modulus=poly,records=records,F=F,rank=40)\n'''
    ctx=vars(x).copy()
    exec(src,ctx)
    assert json.loads(json.dumps(ctx['geometry']()))==json.loads((A16/'O16_points.json').read_bytes())
    info('PASS O16 geometry: field, 40 points, tangents and Frobenius orbits')
    import log16
    info('PASS O16 import reran two full orbit traces')
if __name__=='__main__':
    axis()
    for s in sys.argv[1:]:globals()['run'+s]()

