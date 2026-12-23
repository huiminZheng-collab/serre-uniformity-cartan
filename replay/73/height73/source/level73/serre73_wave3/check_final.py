"""Fast final check with only the Python standard library. This checks the recorded data, not geometry."""
from pathlib import Path
import json
if not __debug__:raise RuntimeError("enable assertions")
root=Path(__file__).resolve().parent
q=293
def load(path):return json.loads((root/path).read_bytes())
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
def cross(x,y):return [x[i]*y[j]-x[j]*y[i] for i,j in [(1,2),(2,0),(0,1)]]
def matrow(x,M):return [dot(x,r)%q for r in zip(*M,strict=True)]
five=load('fixed/five.json')
scalar=load('fixed/scalar.json')
raw=load('fixed/nu.json')
image=load('third_audit/image_results.json')
joint=load('third_audit/joined73.json')
inv=load('../serre73_wave2/curve/one_test.json')
centers=load('../serre73_wave2/curve/tangents.json')
cert=load('third_audit/joined_cert.json')
direct=[load('packet25/directfix%d.json'%s) for s in [397112,727301]]
pair=load('fixed/powers.json')[0]
t={2:-16,5:-33,13:-27,20:-46}
keys={'-7','-11','-28','-43','-163'}
assert all(set(z)==keys for z in (five,scalar,image,joint,inv,centers))
assert len(cert)==15
for n,k in [('20',1005),('2',879)]:
    assert len(raw['cert'][n]['cusp'])==k
    for obj in direct:assert obj[n]['cusp']==raw['cert'][n]['cusp']
print('PASS F20 and F2 cusp comparisons, both independent seeds')
for D in sorted(keys,key=lambda x:-int(x)):
    c=centers[D];y=c['point']
    y2=[y[i]*y[j]%q for i,j in pair]
    rho=image[D]['rho']
    assert len(y)==228 and len(y2)==648
    z=five[D];ns=z['indices']
    assert ns==c['indices']==inv[D]['indices']==image[D]['indices']
    t0=[t[i] for i in ns]
    Q=c['Q'];a=inv[D]['coeff']
    assert dot(t0,a)==0 and dot(Q,a)%q==0 and any(x%q for x in a)
    nu=[]
    for i,n in enumerate(ns):
        R=raw['cert'][str(n)]
        v=rho*dot(y2,R['u'])*pow(dot(y,R['x']),-1,q)%q
        if n in [2,20]:
            for obj in direct:assert obj[str(n)]['values'][D]==v
        assert raw['values'][D]['fix'][i]==v
        J=cert[f'{D}:{n}']
        assert dot(y[:len(J['lambda_coeff'])],J['lambda_coeff'])%q==1
        value=(v-2*image[D]['image'][i])%q
        assert value==J['value']==rho*dot(y2,J['num'])%q
        nu.append(value)
    assert z['nu']==joint[D]['nu']==nu
    H=scalar[D]['H'];assert z['H']==H and scalar[D]['Q']==Q
    L=[(u-v)%q for u,v in zip(nu,H)]
    assert scalar[D]['L']==z['L']==L
    x=dot(L,a)%q
    det=dot(cross(t0,Q),L)%q
    assert det==scalar[D]['det']==z['det'] and det
    assert x==joint[D]['LZ']==z['LZ'] and x
    assert dot(nu,a)%q==z['nuZ']==joint[D]['nuZ'] and dot(H,a)%q==z['HZ']==joint[D]['HZ']
    possible=[b for b in range(q) if all(r%q==0 for r in cross(t0,[u+b*v for u,v in zip(L,Q)]))]
    assert not possible
    print('D',D,'nu',z['nuZ'],'H',z['HZ'],'L',x,'det',det,'remaining',possible)
print('PASS conditional exclusion in all five residue discs. Assumptions in README_zh.md.')
