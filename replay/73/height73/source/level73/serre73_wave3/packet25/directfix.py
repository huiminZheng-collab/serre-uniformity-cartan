"""Direct interpolation of both F20 and F2, no Hecke transport of differentials.
Use a simultaneous tall system with a prescribed initial numerator jet.
Share only the original basis and the saved cusp expansions with fixed/.
"""
import sys,json,time,os
from pathlib import Path
from random import Random
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
home=Path(__file__).resolve().parent
wave=home.parents[1]/'serre73_wave2'
sys.path.insert(0,str(wave/'curve'))
from forms import *
from flint import fq_default_ctx,fmpz_mod_poly_ctx
F=fq_default_ctx(q,2,'w',modulus=fmpz_mod_poly_ctx(q)([-2,0,1]),fq_type='FQ_NMOD')
assert F.gen()**2==2
def get(f):return json.loads(f.read_bytes())
start=time.monotonic()
def msg(*a):print(round(time.monotonic()-start,2),*a,flush=True)
def lin(co,H):return sum((int(a)*b for a,b in zip(co,H)if a),po([]))
def value(co,H):return sum((int(a)*b for a,b in zip(co,H)if a),F.zero())
def vals(r):return tuple(tuple(int(a)for a in x.to_list())for x in r)
def conj(r):return [x.frobenius() for x in r]
def norm(v):
    w=next(x for x in v if x!=0)
    return [x/w for x in v]
def ceval(H,n):
    v=[]
    for t in H:
        w=list(map(int,t.truncate(n).coeffs()))
        v.append(w+[0]*(n-len(w)))
    return mat(v).transpose()
def fit(M,b,tag):
    n=M.ncols()
    unq=piv(M.transpose())
    msg(tag,M.nrows(),n,len(unq))
    assert len(unq)==n
    L=M.tolist();B=b.tolist()
    X=mat([L[i]for i in unq]).solve(mat([B[i]for i in unq]))
    assert M*X==b
    return X
def supports():
    rows=[];seen=set()
    def add(v,a,b):
        V=norm([F(x)for x in v])
        x,y=vals(V),vals(conj(V))
        assert x not in seen and y not in seen
        seen.update((x,y))
        rows.append((V,(a,b),1 if x==y else 2))
    for n in [44,80]:
        for data in get(home/f'coords{n}.json'):
            for row in data['rows']:add(row['P'],2 if n==44 else 1,0)
    for j,V in get(wave/'logs'/'inners.json')['-31']:add(V,2,0)
    for row in get(home/'coords8.json')['rows']:
        P=[F(x) for x in row['P']]
        if vals(P)<vals(conj(P)):add(row['P'],0,1)
    add(read('tangents.json')['-7']['point'],0,2)
    assert len(seen)==195
    assert [sum(m[i]*d for _,m,d in rows) for i in (0,1)]==[164,38]
    msg('geometric supports',len(seen),'closed',len(rows))
    return rows
def monomials(W,rng):
    def make(H,k,d,n):
        first=list(range(228));rng.shuffle(first)
        ps=[(i,j)for i in first[:k]for j in range(len(H))]
        L=[W[i].mul_low(H[j],1261)for i,j in ps]
        sel=piv(ceval(L,n))
        msg('power span',len(sel),d)
        assert len(sel)==d
        return [ps[i]for i in sel],[L[i]for i in sel]
    I,U=make(W,9,648,841)
    J,V=make(U,4,1068,1261)
    return I,U,J,V
def interpolate(W,I,U,J,V,points,rng,cen):
    A=read('basis.json')['A']
    def expand(M,r):
        cols=list(zip(*(z.to_list() for z in M)))
        return [list(map(int,v))for v in cols[:r]]
    H=mat([a for x,_,d in points for a in expand(x,d)])
    Z=kernel(H)
    assert Z.ncols()==33
    def draw():return vec(Z*mat([[rng.randrange(q)]for _ in range(Z.ncols())]))
    hz=[rng.randrange(q)for _ in range(228)]
    while not all(value(hz,x)!=0 for x,_,d in points):hz=[rng.randrange(q)for _ in range(228)]
    for attempt in range(10):
        s,t=draw(),draw()
        if not all(sum(int(a)*b for a,b in zip(s,P))%q for P in A+[v['point']for v in cen.values() if v['j']!=141]):continue
        S,T,H=lin(s,W),lin(t,W),lin(hz,W)
        X=po([0,1])
        wr=(S.derivative()*X).mul_low(H,1261)-(H.derivative()*X).mul_low(S,1261)
        nv=vec(fit(ceval(V,1261),ceval([wr],1261),'cubic Wronskian'))
        assert lin(nv,V)==wr
        def ev(x):
            y=[x[i]*x[j] for i,j in I]
            z=[x[i]*y[j] for i,j in J]
            return y,value(nv,z)/value(hz,x)
        evals=[ev(x)for x,_,d in points]
        if all(a!=0 for y,a in evals):break
    else:raise RuntimeError('no acceptable denominator')
    assert S[0]!=0
    # u/S=v/T. Prescribe residues directly, then fix the regular ambiguity
    # by setting [X^1],...,[X^193] of the first numerator to zero.
    L=table(ceval([T.mul_low(x,1261)for x in U]+[-S.mul_low(x,1261)for x in U],1261))
    rhs=[[0,0]for _ in range(1261)]
    for (y,a),(_,m,d)in zip(evals,points):
        L.extend([row+[0]*648 for row in expand(y,d)])
        rhs.extend(expand([m[0]*a,m[1]*a],d))
    for r in A:
        L.append([r[i]*r[j]%q for i,j in I]+[0]*648)
        r0=sum(int(a)*b for a,b in zip(s,r))%q
        assert r0
        rhs.append([(-n*r0*pow(36,-1,q))%q for n in (164,38)])
    L.extend([row+[0]*648 for row in table(ceval(U,194))[1:]])
    rhs.extend([[0,0]for _ in range(193)])
    mat0=mat(L);rhs0=mat(rhs)
    X=fit(mat0,rhs0,'simultaneous direct numerator system')
    return s,t,table(X.transpose())
def normalize(s,t,R,I):
    A=read('basis.json')['A']
    C=mat(read('basis.json')['C'])
    low=[];high=[];deltas=[]
    for a in [11,28,29,36]+[j for j in range(4,25) if j!=11]+[1]:
        m={11:50,28:34,29:10,36:7}.get(a,6)
        N=q*m+1
        raw=np.fromfile(home.parent/'third_audit'/f'cusp{a}.bin',dtype='<u2').reshape(228,-1)
        assert raw.shape[1]>=N and A[a-1]==raw[:,0].tolist()
        E=[po(r.tolist())for r in raw[:,:N]]
        if a==1:assert E==base(a,N)
        den=lin(s,E)
        assert den[0]
        E2=[E[i].mul_low(E[j],N)for i,j in I]
        inv=den.inverse_series_trunc(N)
        vals0=[lin(co[:648],E2).mul_low(inv,N)for co in R]
        assert all((36*int(v[0])+n)%q==0 for v,n in zip(vals0,(164,38)))
        for j in range(1,m+1):
            low.append(raw[:,j].tolist())
            high.append(raw[:,q*j].tolist())
            deltas.append([(int(w[j])-int(w[q*j]))%q for w in vals0])
        if a==1:Ws=E;orig=vals0
    B=mat(low)*C;D=mat(high)*C
    assert B*mat(read('T293.json'))==D
    sol=fit(D-B,mat(deltas),'Cartier from alternative cusps')
    corrections=table((C*sol).transpose())
    return corrections,[u+lin(c,Ws)for c,u in zip(corrections,orig)]
def eval_center(center,s,I,num,corr):
    y=center['point'];tan=center['tangent']
    w=vec(mat([y])*mat(read('basis.json')['C']))
    k=next(i for i,a in enumerate(w)if a)
    factor=tan[k]*pow(w[k]*p,-1,q)%q
    assert [a*factor*p%q for a in w]==tan
    dot=lambda x,y:sum(a*b for a,b in zip(x,y))%q
    return factor*(dot(num,[y[i]*y[j]for i,j in I])*pow(dot(s,y),-1,q)+dot(corr,y))%q
def run(seed):
    rng=Random(seed)
    W=base(1,1261)
    I,U,J,V=monomials(W,rng)
    pts=supports()
    centers=read('tangents.json')
    s,t,R=interpolate(W,I,U,J,V,pts,rng,centers)
    corrections,expanded=normalize(s,t,R,I)
    nu=get(home.parent/'fixed'/'nu.json')
    out=dict(seed=seed,monomials=I,s=s,t=t)
    for n,A,u,c in zip(['20','2'],R,expanded,corrections):
        # The shared denominator vanishes at -7 because of F2. Reclear F20 alone
        # using a denominator that avoids all five centres, prior to comparison.
        den=s;num=A[:648]
        if n=='20':
            H=mat([list(map(int,row))for V0,m,d in pts if m[0] for row in list(zip(*(z.to_list() for z in V0)))[:d]])
            Z=kernel(H)
            for attempt in range(100):
                den=vec(Z*mat([[rng.randrange(q)] for _ in range(Z.ncols())]))
                if all(sum(a*b for a,b in zip(den,w['point']))%q for w in centers.values()):break
            else:raise ValueError
            S=lin(s,W)
            Z0=lin(num,U).mul_low(lin(den,W),1261)
            num=vec(fit(ceval([S.mul_low(y,1261)for y in U],1261),ceval([Z0],1261),'reclear F20 alone'))
            assert lin(num,U).mul_low(S,1261)==Z0
        z=nu['cert'][n]['cusp']
        assert len(z)==(1005 if n=='20' else 879)
        checked=[int(u[i])for i in range(len(z))]
        assert checked==z
        msg('F',n,len(z),'coefficients match')
        results={}
        # F2 is regular at every center except -7. Also compare at unused centers
        # by evaluating the earlier rational expression there when its denominator is a unit.
        P=get(home.parent/'fixed'/'powers.json')[0]
        for D,y in centers.items():
            if n=='2' and D=='-7':continue
            r=eval_center(y,den,I,num,c)
            results[D]=r
            inds=read('one_test.json')[D]['indices']
            if int(n) in inds:assert r==nu['values'][D]['fix'][inds.index(int(n))]
            ref=nu['cert'][n]
            if sum(v*w for v,w in zip(ref['x'],y['point']))%q:
                assert eval_center(y,ref['x'],P,ref['u'],[0]*228)==r
        msg('F',n,'values',results)
        out[n]=dict(cusp=checked,u=A[:648],v=A[648:],corr=c,values=results,den=den,num=num)
    path=home/f'directfix{seed}.json'
    obj=json.dumps(out,separators=(',',':'))
    if path.exists():assert json.loads(obj)==get(path)
    else:path.write_text(obj)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 397112)
