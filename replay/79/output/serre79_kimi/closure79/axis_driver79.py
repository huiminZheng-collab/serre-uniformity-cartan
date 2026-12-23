from axis79 import *
from flint import nmod_poly
from math import isqrt
def factor_for(D):
    H=read(root/'support_packets.json')[str(D)]['class_polynomial']
    fac=nmod_poly(H,q).factor()[1]
    return [(list(map(int,f.coeffs())),m) for f,m in fac]
def ordinary_trace(D,h):
    d=len(h)-1;target=4*q**d
    for f in range(1,1000000):
        z=target+D*f*f
        if z<=0:break
        t=isqrt(z)
        if t*t==z:return t
    raise AssertionError(('no ordinary trace',D,h))
def save_axis(D,h,t,cmtrace):
    K,R,j,delta,U,V,ep,info,mat=setup(D,h,t,cmtrace)
    save(f'axis{-D}.json',info)
    save(f'stage_axis{-D}.json',dict(stage='cm_axis',D=D,complete=True,marks={k:len(v) for k,v in info['marks'].items()}))
    return K,R,j,delta,U,V,ep,info,mat
if __name__=='__main__':
    for D in map(int,sys.argv[1:] or [-48]):
        for h,m in factor_for(D):
            assert m==1
            t=0 if pow(D%q,(q-1)//2,q)==q-1 else None
            if t is None:t=ordinary_trace(D,h)
            cm={-48:0,-32:4,-44:2,-56:0,-55:1,-52:2,-40:4,-31:5,-20:6,-64:0}[D]
            save_axis(D,h,t,cm)
    print('PASS requested axes',flush=True)
