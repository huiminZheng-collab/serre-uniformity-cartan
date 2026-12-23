from forms79 import *
from hashlib import sha256
rankdir=here.parent/'rank79'
def get(f):return json.loads((rankdir/f).read_bytes())
def powers(A,v):
    cols=[]
    for _ in range(g):
        cols.append(vec(v));v=A*v
    return mat(cols).transpose()
def main():
    assert pow(zeta,p,q)==1 and zeta!=1 and pow(nu,(p-1)//2,p)==p-1
    integral=get('integral79.json');central=get('centralizer317.json')
    T=mat(read('T7.json'));P=T.charpoly()
    assert P.gcd(P.derivative())==1
    assert P==po([u%q for u in integral['P']])==po(central['P7'])
    unit,dPi,_=P.derivative().xgcd(P)
    assert unit==1 and P.derivative()*dPi%P==1
    K=None;k=None
    for k in range(g):
        K=powers(T,mat([[int(i==k)] for i in range(g)]))
        if K.rank()==g:break
    assert K.rank()==g
    print('cyclic column',k,'det',K.det(),flush=True)
    Ki=K.inv()
    def evaluate(v):
        assert len(v)<=g
        w=K*mat([[i] for i in v+[0]*(g-len(v))])
        return powers(T,w)*Ki
    traces={}
    for m in (7,2,3):
        B=mat(read(f'T{m}.json'))
        W=po(integral['T'][str(m)])*dPi%P
        X=evaluate(list(map(int,W.coeffs())))
        print('T',m,'coordinate match',B==X,'commutes',B*T==T*B,flush=True)
        assert B==X and B*T==T*B
        traces[m]=sum(int(B[i,i]) for i in range(g))%q
        print('T',m,'trace',traces[m],'matrix OK',flush=True)
    X=evaluate(central['coordinates']['317'])
    assert X*T==T*X
    I=T**0
    XP=X.charpoly()
    scalars=dict(trace=sum(int(X[i,i]) for i in range(g))%q,det=int(X.det()),det_I_minus=int((I-X).det()))
    assert scalars['det']==int(XP(0)) and scalars['det_I_minus']==int(XP(1))
    assert scalars['det']==central['T317']['det']
    assert scalars['det_I_minus']==central['T317']['det_I_minus']
    print('T317 direct scalars',scalars,'upstream det field',central['T317']['det'],flush=True)
    assert scalars['det'] and scalars['det_I_minus']
    write('T317.json',table(X))
    result=dict(stage='hecke_bridge',separator=7,cyclic_column=k,cyclic_determinant=int(K.det()),curve_traces=traces,T317=scalars,upstream_det317_sign_field=central['T317']['det'],input_sha256={f:sha256((rankdir/f).read_bytes()).hexdigest() for f in ['integral79.json','centralizer317.json','block79.json']})
    write('hecke_bridge.json',result)
    print('T317',scalars,flush=True)
    print('PASS curve and modular-symbol Hecke coordinates',flush=True)
if __name__=='__main__':main()
