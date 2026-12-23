"""Check phi_2 and the degree convention of CM point sums on X_ns^+(79).
The use of the inner Cartan marking and Hecke compatibility is a geometric input.
Kimi's files are read only. All saved vectors here use unreduced multiplicities in the divisor.
"""
import json
from pathlib import Path
if not __debug__:raise RuntimeError('enable assertions')
out=Path(__file__).resolve().parent
cl=out.parent/'serre79_kimi'/'closure79'
q=317
def get(s):return json.loads((cl/s).read_bytes())
def phi(x):
    return [x**3-162000*x*x+8748000000*x-157464000000000,1488*x*x+40773375*x+8748000000,-x*x+1488*x-162000,1]
def root(h,x):return [a-b*x for a,b in zip([0]+h,h+[0],strict=True)]
H=get('support_packets.json')
for d,x,y in [(-32,8000,8000),(-44,-32768,None),(-64,287496,1728)]:
    h=H[str(d)]['class_polynomial']
    assert phi(x)==(h if y is None else root(h,y))
    print('Phi_2 at',x,'H',d,'additional root',y)
assert phi(1728)==root(root([-1728,1],287496),287496)
M=get('T2.json')
def T(v):return [sum(i*j for i,j in zip(row,v,strict=True))%q for row in zip(*M,strict=True)]
def combine(*terms):
    v=[sum(k*x for (k,_),x in zip(terms,row,strict=True))%q for row in zip(*(y for _,y in terms),strict=True)]
    assert len(v)==228
    return v
v4,v11,v16=[get(f'logs/-{d}_{j}.json')['log'] for d,j in [(4,143),(11,200),(16,294)]]
assert T(v4)==combine((1,v4),(2,v16))
print('PASS T2 Y-4 = Y-4 + 2 Y-16 on all 228 log coordinates')
v8=get('ss8.json')['log']
v32=combine((1,T(v8)),(-1,v8))
v44=T(v11)
v64=combine((1,T(v16)),(-1,v4))
old=get('known_support_logs.json')
assert old['-32']==v32
for D,v in [(-44,v44),(-64,v64)]:
    print(D,'coordinates different from current Kimi data',sum(x!=y for x,y in zip(old[str(D)],v,strict=True)))
v23=old['-23']
R=combine((2,v23),(2,v32),(2,v44))
o=json.loads((out/'O48_trial.json').read_bytes())['v']['O']
F=combine((1,o),(1,R))
print('v(F12) candidate prefix',F[:10])
(out/'transport79_trial.json').write_text(json.dumps(dict(Y32=v32,Y44=v44,Y64=v64,F12_minus_O48=R,F12=F),separators=(',',':')),encoding='ascii')
print('Conditional candidates only. No claim on third-kind differentials or seven-disc uniqueness.')
