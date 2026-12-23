"""Use the Tate cyclic branches and extra coefficients, without join79's trace_series."""
from part import *
from core import source,dot
from math import gcd
from itertools import combinations
from functools import lru_cache
from fractions import Fraction
from flint import nmod_mat
N=48
J=read('rank79.json')['centers']
certs={i:read(f'nu{i}.json') for i in (2,4,16)}
certs[12]=read('f12_certificates.json')
P,_=source('powers.json')
cen={b:read(f'normalized/cusp{b}.json')['jets'] for b in range(1,40)}
raw={nm:read(f'{nm}/normalized.json')['jets'] for nm in ['O8','O16','O64','Y55']}
def branch(n,b,i,label):
    # a*e=n. Pullback factor a/e. Sum the allowed translations b0 mod e.
    acc=Fraction()
    for a in range(1,n+1):
        if n%a: continue
        e=n//a
        if i*e%a: continue
        k=i*e//a
        j=b*a*pow(e,-1,79)%79
        # For n=2,4,12,16 the only common prime can be 2.
        assert gcd(a,e) in (1,2,4)
        mult=e if k%e==0 else 0
        if gcd(a,e)>1 and (2*k)%e==0:mult-=e//2
        acc+=Fraction(a*mult,e)*cen[min(j,79-j)][label][k]
    assert acc.denominator==1
    return acc.numerator%317

def fixed(n,b,i):
    r=lambda key:raw[key][str(b)][i]
    y=lambda s:cen[b]['center'+str(-s)][i]
    tr=lambda s:branch(2,b,i,'center'+str(-s))
    if n==2:return (r('O8')+y(8)+y(4))%317
    if n==4:return (r('O16')+y(16))%317
    if n==12:return (cen[b]['remainder'][i]+2*(tr(8)-y(8)+tr(11)))%317
    if n==16:return (r('O64')+2*r('Y55')+tr(16)-y(4))%317
    raise AssertionError

def audit_series():
    total=0
    for b in range(1,40):
        f=cusp(b,N)
        g=[f[i].mul_low(f[j],N) for i,j in P]
        fixedjets={n:[fixed(n,b,i) for i in range(N)] for n in certs}
        for D,packet in J.items():
            for ns,data in packet['columns'].items():
                n=int(ns);r=certs[n][D]
                z=[(fixedjets[n][i]-2*branch(n,b,i,'center'+D))%317 for i in range(N)]
                assert (z[0]*39-2*data['trace']-{2:0,4:39,12:0,16:78}[n])%317==0
                lhs=lin(r.get('den',r.get('lambda_coeff')),f).mul_low(po(z),N)
                rhs=lin(r['num'],g)
                assert lhs==rhs,(n,D,b,next(i for i in range(N) if lhs[i]!=rhs[i]))
                total+=N
        if b%10==0:note('checked cusp',b,total)
    assert total==39*N*25
    return total

def rank():
    T=source('tangents.json')
    dets={}
    for D,packet in J.items():
        x=T[D]['point'];y2=[x[i]*x[j]%317 for i,j in P]
        y=vec(mat([x])*m.C)
        i=next(j for j,a in enumerate(y) if a)
        scale=T[D]['tangent'][i]*pow(79*y[i],-1,317)%317
        for n,data in packet['columns'].items():
            r=certs[int(n)][D]
            den=dot(x,r.get('den',r.get('lambda_coeff')))
            assert den and dot(y2,r['num'])*scale*pow(den,-1,317)%317==data['nu']
            assert (data['nu']-data['H_fixed']-data['H_image'])%317==data['L']
        dets[D]={}
        for triple in combinations(packet['columns'],3):
            R=[[packet['columns'][j][s] for j in triple] for s in ['trace','Q','L']]
            dets[D][','.join(triple)]=int(mat(R).det())
        for ns,t in packet['tests'].items():
            assert dets[D][ns+',12,16']==t['determinant']!=0
            a=t['coefficients']
            assert gcd(*a)==1 and sum(u*v for u,v in zip(t['rows'][0],a))==0
            assert not dot(t['rows'][1],a) and dot(t['rows'][2],a)==t['L_Z']!=0
    note('all triples',dets)
    return dets
if __name__=='__main__':
    d=rank()
    total=audit_series()
    put('review.json',dict(determinants=d,coefficients=total,terms=N,per_column_extra_terms={'2':14,'4':14,'12':16,'16':15}))
    note('PASS',total)
