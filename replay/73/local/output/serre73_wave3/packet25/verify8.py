"""Check the separate O(-8) calculation against conductor doubling to O(-32)."""
from down import *
def extra(K,R,w):
    x=8000
    # Polynomial in the target coordinate obtained by evaluating Phi_2 at 8000.
    phi2=[x**3-162000*x*x+8748000000*x-157464000000000,1488*x*x+40773375*x+8748000000,-x*x+1488*x-162000,1]
    c0,c1=12167000000,-52250000
    assert phi2==[-x*c0,c0-x*c1,c1-x,1]
    a=(-c1*pow(2,-1,q))%q
    b,=[i for i in range(1,147)if (a*a+2*i*i+c1*a+c0)%q==0]
    j=K(a)+b*w
    assert j*j+c1*j+c0==0 and j.frobenius()!=j
    c=(a*a+2*b*b+c1*a+c0)//q;d=(2*a*b+c1*b)//q
    u,v=mul2(((-c)%q,(-d)%q),invj(2*a+c1,2*b))
    X,Y=a+q*u,b+q*v
    assert not (X*X+2*Y*Y+c1*X+c0)%(q*q) and not ((2*X+c1)*Y)%(q*q)
    k=j/(j-1728)
    A,B=-3*k,-2*k
    chi=lambda x:0 if x==0 else 1 if x**((q*q-1)//2)==1 else -1
    t=-sum(chi(x**3+A*x+B) for a in range(q) for b in range(q)for x in [K(a)+b*w])
    assert abs(t)==2*q
    return {'-32':[dict(j=[a,b],lift=[X,Y],trace_square=t)]}
def coords8(env):
    E,d=coeff_jets(env,1)
    E=E[:,0,:]
    def con(P):
        return np.stack(mul2(mul2(E.T,E[P,:].T),d),axis=1)
    return {tuple(map(tuple,normalize(P))) for _,_,P in evaluate(env,con)}
def main():
    env=setup(-8,701)
    K,R,j,w,*_=env
    data=extra(K,R,w)
    print('conductor 2',data,flush=True)
    v=read(home/'log8.json')
    images=list(descend(env,data))
    same,=[e for e in images if e[-1]['D']==-8]
    assert coords8(same)=={key(r) for r in v['rows']}
    a,b=sorted((e for e in images if e[-1]['D']==-32),key=lambda e:e[-1]['j'])
    assert {conj(P)for P in coords8(a)}==coords8(b)
    rec=compute(a,False)
    actual=np.asarray(combine(rec)['O'],dtype=np.int64)
    I=np.eye(193,dtype=np.int64)
    T2=np.asarray(read(base/'T2.json'),dtype=np.int64)
    expected=np.asarray(v['v']['O'],dtype=np.int64)@(T2-I)%q
    assert np.array_equal(expected,actual)
    print('O(-32)',actual[:8],'O(-8)(T2-I)',expected[:8])
    print('rank T2-I',nmod_mat(((T2-I)%q).tolist(),q).rank())
    print('PASS complete axis transport and 193 coordinates of T2 test')
    path=home/'verify8.json'
    obj=json.dumps(dict(coords=rec['rows'],data=data,v=actual.tolist(),weights=rec['weights']),separators=(',',':'))
    if path.exists():assert json.loads(obj)==read(path)
    else:path.write_text(obj)
if __name__=='__main__':main()
