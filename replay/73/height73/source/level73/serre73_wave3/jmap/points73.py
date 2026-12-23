"""Check j and distinctness for the entire set of supplied marked projective points, including Frobenius conjugates."""
from jmap73 import *
from collections import Counter
def coords():
    for D,w in read('tangents.json').items():
        yield int(D),[w['j'],0],[[x,0] for x in w['point']],'Y'
    for D,V in aux('logs/inners.json').items():
        for j,r in V:yield int(D),[j,0],[[x,0] for x in r],'Y'
    for d in [8,20,44,80]:
        a=load(f'../packet25/coords{d}.json')
        for t in (a if isinstance(a,list) else [a]):
            for x in t['rows']:yield t['D'],t['j'],x['P'],x['type']
    for r in load('../packet13/coords13.json'):yield r['D'],r['j'],r['coord'],r['kind']
def allpts():
    seen={}
    assert pow(2,146,q)==q-1
    repeated=0
    for d,j,v,k in coords():
        assert len(v)==228 and len(j)==2
        a,b=next((u,w) for u,w in v if u or w)
        inv=pow((a*a-2*b*b)%q,-1,q)
        z=tuple((((a*u-2*b*w)*inv)%q,((a*w-b*u)*inv)%q) for u,w in v)
        assert next(x for x in z if any(x))==(1,0)
        if z in seen:
            assert d==-8 and seen[z]==(d,tuple(j),k)
            repeated+=1
            continue
        seen[z]=d,tuple(j),k
        y=tuple((u,-w%q) for u,w in z)
        if z!=y:
            assert y not in seen
            seen[y]=d,(j[0],-j[1]%q),k
        else:assert not j[1]
    assert repeated==18
    assert len(seen)==356
    ord0=aux('logs/centers.json')['-43']
    assert tuple((x,0) for x in ord0) in seen
    counts=Counter((d,k) for d,j,k in seen.values())
    note('marked point counts',sorted(counts.items()))
    assert Counter(d for d,j,k in seen.values())=={-7:1,-11:1,-28:1,-43:1,-163:1,-8:36,-20:76,-44:3,-80:152,-52:76,-51:2,-31:3,-83:3}
    # Check closed j orbits against independently supplied packet list.
    packet=aux('divisors/packets.json')
    for d,w in packet.items():
        expected=set()
        for r in w:
            a,b=r['j']
            expected.update([(a,b),(a,-b%q)])
        assert expected=={j for t,j,k in seen.values() if t==int(d)},d
    rational=sum(all(b==0 for a,b in z) for z in seen)
    note('geometric',len(seen),'rational',rational,'quadratic',(len(seen)-rational)//2)
    assert rational==14
    return seen
def check_all(S,charts):
    mon=charts[0]['monomials']
    assert all(r['monomials']==mon for r in charts)
    U=np.asarray(list(S.keys()),dtype=np.int64)
    x,y=U[:,:,0],U[:,:,1]
    a=np.ones((len(x),len(mon)),dtype=np.int64)
    b=0*a
    for t in np.asarray(mon).T:
        z=x[:,t];w=y[:,t]
        a,b=(a*z+2*b*w)%q,(b*z+a*w)%q
    j=np.asarray([v[1] for v in S.values()],dtype=np.int64)
    J=j[:,0,None];W=j[:,1,None]
    def evals(k):
        C=np.asarray([r[k] for r in charts],dtype=np.int64).T
        assert len(mon)*(q-1)**2<2**63
        return (a@C)%q,(b@C)%q
    u,v=evals('num')
    s,t=evals('den')
    assert not np.any((u-s*J-2*t*W)%q)
    assert not np.any((v-s*W-t*J)%q)
    zero=(s==0)&(t==0)
    assert not np.any(np.all(zero,axis=1))
    return np.sum(zero,axis=0).tolist()
def run():
    S=allpts()
    only='--single' in sys.argv
    charts=[load(f'j{k}.json') for k in range(1 if only else 5)]
    bad=check_all(S,charts)
    note('zero denominators in charts',bad)
    i=bad.index(0)
    if not only:save('j_all.json',charts[i])
    note('verified j at 356 distinct points on common chart',i)
    note('PASS')
if __name__=='__main__':run()
