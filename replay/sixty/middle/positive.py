from fractions import Fraction as Q
from math import prod,lcm,factorial,comb
from pathlib import Path
import json
assert __debug__
def dual(b):
    return [(-1)**j*sum(comb(i+1,j+1)*v for i,v in enumerate(b)if i>=j) for j in range(len(b))]
def moment(b,s):
    return sum(v*prod((s+j)/(j+1)for j in range(i))for i,v in enumerate(b))
def positive(a):
    # Bernstein coefficients of (1-t)^n P(t/(1-t)), exact dyadic subdivision.
    n=len(a)-1
    b=[x/comb(n,i)for i,x in enumerate(a)];k=lcm(*(x.denominator for x in b))
    b=[int(k*x)for x in b];leaves=[]
    def rec(v,path):
        if min(v)>0:leaves.append(path);return
        assert len(path)<30 and v[0]>0 and v[-1]>0
        left=[];right=[]
        while v:
            left.append(v[0]<<(len(v)-1));right.append(v[-1]<<(len(v)-1))
            v=[x+y for x,y in zip(v,v[1:])]
        rec(left,path+'0');rec(right[::-1],path+'1')
    rec(b,'')
    return leaves

weights=json.loads(Path(__file__).with_name('weights.json').read_bytes())['weights']
b=list(map(Q,weights['b']))
assert len(b)==21 and b[0]==1
d=dual(b);assert dual(d)==b
for j in range(5):assert moment(b,Q(j,2))==moment(d,Q(4-j,2))
cert=dict()
for name,a,B in [('P',b,3),('Q',d,2)]:
    c=[t/factorial(i)for i,t in enumerate(a)]
    env=[Q(B,2**i*factorial(i))-(c[i]if i<=20 else 0)for i in range(41)]
    cert[name]=positive(c);cert[name+' envelope']=positive(env)
print('positive leaves',[(k,len(v))for k,v in cert.items()])

assert cert==weights['leaves'] and d==list(map(Q,weights['dual']))
