"""Identify the differential basis with the level-73 Hecke data modulo 293."""
from forms import *
from math import isqrt
rankdir=here.parent.parent/'serre73_wave1'/'rank'
def get(f):return json.loads((rankdir/f).read_bytes())
def powers(A,v):
    cols=[]
    for _ in range(g):
        cols.append(vec(v))
        v=A*v
    return mat(cols).transpose()
def main():
    assert pow(zeta,p,q)==1 and zeta!=1 and pow(nu,36,p)==p-1
    T=mat(read('T5.json'))
    P=T.charpoly()
    assert P.gcd(P.derivative())==1 and P==po([u%q for u in get("integral73.json")["P"]])
    S=get("span73.json")
    L=mat([S["T"][str(i)] for i in S['selected']])
    assert L.ncols()==L.nrows()==g and L.det()
    for k in range(g):
        K=powers(T,mat([[int(i==k)] for i in range(g)]))
        if K.rank()==g:break
    assert K.rank()==g
    print('cyclic column',k,'det',K.det(),flush=True)
    def evaluate(v):
        assert len(v)<=g
        w=K*mat([[i] for i in v+[0]*(g-len(v))])
        return powers(T,w)*K.inv()
    for m in (2,3,5):
        B=mat(read(f'T{m}.json'))
        assert B==evaluate(S['T'][str(m)]) and B*T==T*B
        print('T',m,'trace',sum(int(B[i,i]) for i in range(g))%q,'matrix OK')
    D=get('aux73.json')['293']
    V=po([n%q for n in D['numerator']])
    assert (po(D['reduced'])*P.derivative())%P==V%P
    X=evaluate(D['reduced'])
    assert X*T==T*X
    I=mat([[int(i==j) for j in range(g)] for i in range(g)])
    tr=sum(int(X[i,i]) for i in range(g))%q
    print('T293 trace det det(1-T)',tr,X.det(),(I-X).det())
    assert (tr,int(X.det()),int((I-X).det()))==((-178)%q,71,195)
    write('T293.json',table(X))
    print('PASS Hecke coordinates, T293 from modular symbols; independent Cartier checks separate')
if __name__=='__main__':main()
