"""Standard-library replay of the 14 simultaneous comparisons from enclosures.
Does not prove the geometric hypotheses, regenerate individual tables or evaluate the spectral costs.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json
assert __debug__
here=Path(__file__).resolve().parent
g=here.parent
def limits(s):
    a,r=map(F,s.strip('[]').split(' +/- '))
    assert r>=0
    return a-r,a+r
def lo(s):return limits(s)[0]
def hi(s):return limits(s)[1]
def logup(k):
    # log((k+1)/(k-1)), via atanh(1/k) with a geometric tail
    m=36
    return 2*(sum(F(1,(2*i+1)*k**(2*i+1))for i in range(m))+F(1,k**(2*m+1))/(1-F(1,k*k)))
log=3*(logup(5)+3*logup(3))
assert log<F('7.455')
def read(s):return json.loads((here/(s+'.json')).read_bytes())
q=read('weights')['levels']
data=read('comparison')
branches=read('branches')
floors={int(p):int(min(map(F,a))) for p,a in branches.items()}
assert sum(map(len,branches.values()))==100
assert all(min(map(F,a))>floors[int(p)] for p,a in branches.items())
printed=read('printed')
primes=[k for k in range(223,284)if all(k%i for i in range(2,1+isqrt(k)))]
assert len(primes)==14 and set(primes)==set(floors)==set(map(int,data))
six={}
for k,(u,c,f,gap,inc) in read('six').items():
    p,t=k.split('_')
    assert hi(inc)<F('2.4') and lo(gap)>0
    six[int(p),t]=u,hi(c)+F('2.4'),int(f)
min_margin=10000
min_slope=10000
for p in primes:
    w=q[str(p)]
    z=data[str(p)]
    floor=floors[p]
    assert z['floor']==floor and 10<F(z['threshold'])<=F(z['middle'])
    assert 3*z['N']<p
    base=hi(w['K'])+hi(w['tax'])-lo(w['reserve'])
    cap=[base+88*hi(w['slope'])+hi(w['low'])]
    for i,(u,C,f) in enumerate([six[p,'10'],six[p,z['middle']],(z['u'],hi(z['C']),0)]):
        assert lo(u)>0 and C>0 and 0<=f<p*p
        slope=lo(w['G0'])/hi(u)*(1-F(f,p*p))-hi(w['slope'])
        assert 0<slope<=hi(z['slopes'][i])
        min_slope=min(slope,min_slope)
        t=base+hi(w['low' if not i else 'high'])+hi(w['G0'])/lo(u)*(C+log)
        assert t>=lo(z['costs'][i+1]) and abs(t-hi(z['costs'][i+1]))<F('1e-6')
        cap.append(t)
    assert max(cap)<floor and abs(max(cap)-hi(z['limit']))<F('1e-6')
    assert 0<max(cap)<F(printed[str(p)],1000)<floor
    assert hi(w['slope'])>=lo(w['slope'])>0 and lo(w['G0'])>0
    margin=floor-max(cap)
    min_margin=min(margin,min_margin)
    print(p,'upper <',int(max(cap)*1000+1),'/ 1000','lower >',floor,'margin >',int(margin*1000),'/ 1000')
assert min_margin>F('21.5217') and min_slope>F('0.000055')
print('PASS 100 branch receipts, 14 prime levels, 56 upper bounds, 42 positive slopes.')
print('Minimum margin > 21.5217 and minimum slope > 0.000055, conditional on inputs.')
