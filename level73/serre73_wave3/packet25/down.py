"""Transport all markings by T_2. Direct jets at -44 and -80 verify the predicted identities."""
from log25 import *
sys.path.insert(0,str(base))
import symbols
def source11():
    hist=home.parents[1]/'serre73_wave1'
    ma=read(hist/'matched293.json')['-11']
    fields=list(map(int,(hist/'table293.txt').read_text().splitlines()[ma['row']-1].split()))
    K=fq_default_ctx(q,4,'z',fq_type='FQ_NMOD');R=fq_default_poly_ctx(K)
    j=K(ma['j']);w=K(2).sqrt()
    assert j==fields[0] and j==48
    k=j/(j-1728)
    dlogs={pow(16,i,q):i for i in range(p)}
    matches=[(U,V,x) for U,V,x,z in symbols.points(q,int(-3*k),int(-2*k),0,K,16,lambda t:dlogs[pow(t,4,q)],Random(103739)) if list(z)==fields[1:]]
    (U,V,(a,b,c)),=matches
    h=b*pow(2,-1,p)%p
    J=normJ((-h%p,-c%p,a,h))
    assert sq(J)==(5,0,0,5)
    ep=int(-prime_function(U,V,-3*k)/prime_function(V,U,-3*k))
    info=dict(D=-11,j=[48,0],marks={'Y':[J]})
    return K,R,j,w,U,V,ep,info
def descend(source,extra=None):
    K,R,j,w,U,V,ep,info=source
    k=j/(j-1728)
    A,B=-3*k,-2*k
    x=R.gen()
    roots=sorted([a for a,m in (x**3+A*x+B).roots()],key=flat)
    assert len(roots)==3
    def pair(a):
        return [int((a+a.frobenius())/2),int((a-a.frobenius())/(2*w))]
    D=info['D']
    pack=read(wave/'divisors'/'packets.json')
    if extra:pack.update(extra)
    for a in roots:
        t=3*a*a+A
        A1=A-5*t;B1=B-7*a*t
        jt=1728*4*A1**3/(4*A1**3+27*B1**2)
        kt=jt/(jt-1728)
        At,Bt=-3*kt,-2*kt
        z=(B1/Bt)/(A1/At)
        d=z.sqrt()
        assert d**4*At==A1 and d**6*Bt==B1
        def image(P):
            x,y=P
            X=(x+t/(x-a))/d**2
            Y=y*(1-t/(x-a)**2)/d**3
            assert Y**2==X**3+At*X+Bt and mul(p,(X,Y),At) is None
            return X,Y
        S,T=image(U),image(V)
        e=-prime_function(S,T,At)/prime_function(T,S,At)
        assert e==ep*ep%q
        H=D if D in (-20,-8) and jt==j.frobenius() else 4*D
        a0,b0=pair(jt)
        data,=[r for r in pack[str(H)]if r['j'][0]==a0 and b0 in (r['j'][1],-r['j'][1]%q)]
        u,v=data['lift']
        if b0!=v%q:v=(-v)%(q*q)
        assert u%q==a0 and v%q==b0
        scalar=data['trace_square']//(2*q)
        assert all(P[0].frobenius(2)==P[0] and P[1].frobenius(2)==scalar*P[1]for P in (S,T))
        row=dict(D=H,j=[a0,b0],lift=[u,v],source=D,source_root=flat(a),source_d=flat(d),source_U=list(map(flat,U)),source_V=list(map(flat,V)),U=list(map(flat,S)),V=list(map(flat,T)),pair=int(e),marks=info['marks'],iota=flat(w),sign=scalar)
        yield K,R,jt,w,S,T,int(e),row
def get_envs():
    envs=[]
    for D,src in [(-20,setup(-20)),(-11,source11())]:
        out=list(descend(src))
        assert len(out)==3
        assert sum(s[-1]['D']==4*D for s in out)==(2 if D==-20 else 3)
        envs.extend(out)
    return envs
def key(r):return tuple(map(tuple,r['P']))
def conj(P):return tuple((a,-b%q)for a,b in P)
def coords(envs,save=True):
    reps=[]
    check={}
    for env in envs:
        info=env[-1]
        E,d=coeff_jets(env,1)
        E=E[:,0,:]
        def con(P):
            a,b=E.T;c,h=E[P,:].T
            return np.stack(mul2(mul2((a,b),(c,h)),d),axis=1)
        rows=evaluate(env,con)
        records=[dict(type=t,J=M,P=normalize(P))for t,M,P in rows]
        pair=tuple(info['j']);D=info['D']
        print('down',D,pair,info['sign'],len(records),records[0]['P'][:3],flush=True)
        h={(r['type'],key(r))for r in records}
        assert len(h)==len(records)
        if D==-20:
            assert h=={(r['type'],conj(key(r)))for r in read(home/'coords20.json')['rows']}
            continue
        if pair[1]>q//2:
            h={(t,conj(P))for t,P in h}
        code=D,pair[0]
        if code in check:
            assert h==check[code][0] and D==-44
            if pair[1]>q//2:continue
            reps.remove(check[code][1])
        if pair[1]==0:assert all(conj(P)==P for t,P in h)
        entry=dict(**info,rows=records)
        reps.append(entry);check[code]=h,entry
    assert len(reps)==4
    assert not check[-44,229][0].intersection(check[-80,229][0])
    assert not ({P for t,P in check[-44,229][0]}&{P for t,P in check[-80,229][0]})
    print('PASS −44 vs −80 disjoint geometric coordinates at j=229 +/-47*iota'.replace('−','-'))
    if save:
        for D in (-44,-80):
            name=home/f'coords{-D}.json'
            obj=json.dumps([r for r in reps if r['D']==D],separators=(',',':'))
            if name.exists():assert json.loads(obj)==read(name)
            else:name.write_text(obj)
    return reps
def main():
    envs=get_envs()
    reps=coords(envs)
    if 'coords' in sys.argv:return
    logs={-44:{},-80:{}}
    for entry in reps:
        e,=[u for u in envs if u[-1]['D']==entry['D'] and u[-1]['j']==entry['j']]
        z=compute(e,checkcoords=False)
        assert all(key(x)==key(y)for x,y in zip(z['rows'],entry['rows']))
        j,t=z['j']
        if not t:assert all(b==0 for r in z['rows'] for f in ['log','tan'] for a,b in r[f])
        D=z['D']
        for r in z['rows']:
            logs[D].setdefault(r['type'],np.zeros(193,dtype=np.int64))
            logs[D][r['type']]+=(2 if t else 1)*np.asarray(r['log'],dtype=np.int64)[:,0]
        name=home/f"jet{-D}_{j}.json"
        obj=json.dumps(z,separators=(',',':'))
        if name.exists():assert json.loads(obj)==read(name)
        else:name.write_text(obj)
    C=np.asarray(read(base/'T2.json'),dtype=np.int64)
    orig={-44:{'Y':read(root/'ss11.json')['log']},-80:read(home/'log20.json')['v']}
    out={}
    for D in (-44,-80):
        out[D]={}
        for t,row in logs[D].items():
            r=np.asarray(orig[D][t],dtype=np.int64)
            target=(r@C-(D==-80)*r)%q
            print('verification',D,t,(row%q)[:6],target[:6],flush=True)
            assert np.array_equal(row%q,target)
            out[D][t]=(row%q).tolist()
    (home/'down.json').write_text(json.dumps(out))
    print('PASS exact T2 transport on all 193 coordinates')
if __name__=='__main__':main()
