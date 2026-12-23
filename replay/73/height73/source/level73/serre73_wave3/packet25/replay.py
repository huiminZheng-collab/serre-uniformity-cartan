"""Basis-change replay, with independent polynomial products for a sample of log coefficients."""
from log25 import *
def verify(env,wt,E,d,logs,cars):
    K,R,j,w,U,V,ep,info=env
    def ext(a,b):return K(int(a))+w*int(b)
    W=[ext(a,b)for a,b in wt]
    scale=R([12*j,12]).inverse_series_trunc(N)*ext(*d)
    rng=Random(11990-info['D'])
    def poly(i):return R([ext(a,b)for a,b in E[i]])
    for _ in range(31):
        i,k=rng.randrange(ns),rng.randrange(ns)
        Z=poly(i).mul_low(poly(k),N).mul_low(scale,N)
        A=sum((W[h]*Z[h]for h in range(N)),K.zero())
        assert ext(*logs[i,k])==A and ext(*cars[i,k])==Z[q-1]
    print('PASS 31 direct FLINT convolution pairs',flush=True)
def run(D):
    fresh=compute(setup(D,99),False,verify)
    original=read(home/f'log{-D}.json')
    def unpack(data):
        return {(r['type'],tuple(map(tuple,r['P']))):(r['tan'],r['log'])for r in data['rows']}
    assert unpack(fresh)==unpack(original)
    assert combine(fresh)==original['v']
    print('PASS changed torsion basis',D,len(fresh['rows']),flush=True)
if __name__=='__main__':
    for D in (-8,-20):run(D)
