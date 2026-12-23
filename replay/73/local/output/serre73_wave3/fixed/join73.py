"""Rebuild both sides of the five linearized tests. One basis per centre, mod 293."""
from core import *
def row(v):return mat([v])
def combine():
    pkt=data('../packet25/down.json')
    e8=data('../packet25/log8.json')['v']
    e20=data('../packet25/log20.json')['v']
    e13=data('../packet13/sums13.json')
    tv=read('tangents.json')
    one=read('one_test.json')
    tests=get(wave/'residual.json')
    nu=data('nu.json')['values']
    V={k:row(x) for k,x in get(wave/'logs'/'sums.json').items()}
    for i in (7,11,28,163):V[str(-i)]=row(get(wave/'logs'/f'ss{i}.json')['log'])
    A=mat(read('T2.json'));B=mat(read('T5.json'));I=A**0
    assert V['-28']==V['-7']*(A-2*I)
    assert V['-43']==row(e13['Y-43'])
    P={2:row(e8['O']),5:row(e20['O'])+row(e20['Y']),13:row(e13['Y-52'])+row(e13['O-52'])+2*row(e13['Y-51'])}
    F={2:P[2]+2*V['-7'],5:P[5]+2*V['-11'],13:P[13]+2*V['-43'],
        20:row(pkt['-80']['Y'])+row(pkt['-80']['O'])+2*row(pkt['-44']['Y'])+2*V['-31']}
    assert F[13]==row(e13['F13'])
    assert F[20]==F[5]*(A-I)+2*V['-11']+2*V['-31']
    beta=mat(get(wave/'height'/'beta.json'))
    K=mat(read('T293.json'));Binv=(I-K).inv()
    assert int(beta.det())==263 and beta.transpose()==beta
    assert int(K.det())==71 and int((I-K).det())==195
    span=get(wave.parent/'serre73_wave1'/'rank'/'span73.json')['T']
    def orb(v):
        out=[]
        for i in range(g):
            out.append(vec(v));v=v*B
        return mat(out)
    out={}
    for D,t in one.items():
        cs=t['coeff'];ns=t['indices']
        assert sum(a*b for a,b in zip(cs,t['trace']))==0
        y=V[D];e=row(tv[D]['tangent'])
        W=orb(y);U=orb(e)
        def apply(n,w,H):
            if n==2:return w*A
            if n==5:return w*B
            if n==13:return row(span['13'])*H
            assert n==20
            v=w*(A*A-3*I)*B
            assert v==row(span['20'])*H-w*B
            return v
        Q=[int((e*beta*apply(n,e,U).transpose())[0,0]) for n in ns]
        assert Q==tv[D]['Q'] and dot(Q,cs)==0
        z=[(F[n]-2*apply(n,y,W))*Binv for n in ns]
        h=[int((e*beta*x.transpose())[0,0]) for x in z]
        H=dot(cs,h)
        checkrow=tests[D]
        h2=(checkrow['k']+sum(dot(checkrow['packet_rows'][str(n)],vec(v)) for n,v in P.items()))%q
        assert H==h2
        v=nu[D]['nu'];L=[(a-b)%q for a,b in zip(v,h)]
        r=dot(cs,L)
        assert (nu[D]['total']-H)%q==r
        witness=int(mat([t['trace'],Q,L]).det())
        assert bool(r)==bool(witness)
        out[D]=dict(indices=ns,coeff=cs,Q=Q,nu=v,H=h,L=L,nuZ=dot(cs,v),HZ=H,LZ=r,det=witness)
        print(D,out[D],flush=True)
    put('five.json',out)
    assert len(out)==5 and all(v['LZ'] for v in out.values())
    print('PASS nonzero on five discs, conditional on the geometric and arithmetic inputs.')
if __name__=='__main__':combine()
