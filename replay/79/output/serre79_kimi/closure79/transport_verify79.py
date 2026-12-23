from pathlib import Path
import json,os
root=Path(__file__).resolve().parent;q=317
def get(f):return json.loads((root/f).read_bytes())
def save(f,x):
    t=root/(f+'.tmp');t.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(t,root/f)
def phi(x):return [x**3-162000*x*x+8748000000*x-157464000000000,1488*x*x+40773375*x+8748000000,-x*x+1488*x-162000,1]
def poly_root(h,x):return [a-b*x for a,b in zip([0]+h,h+[0],strict=True)]
H=get('support_packets.json')
for d,x,y in [(-32,8000,8000),(-44,-32768,None),(-64,287496,1728)]:
    h=H[str(d)]['class_polynomial'];assert phi(x)==(h if y is None else poly_root(h,y))
assert phi(1728)==poly_root(poly_root([-1728,1],287496),287496)
M=get('T2.json')
def T(v):return [sum(i*j for i,j in zip(row,v,strict=True))%q for row in zip(*M,strict=True)]
def combine(*terms):return [sum(k*x for (k,_),x in zip(terms,row,strict=True))%q for row in zip(*(y for _,y in terms),strict=True)]
v4,v11,v16=[get(f'logs/-{d}_{j}.json')['log'] for d,j in [(4,143),(11,200),(16,294)]]
assert T(v4)==combine((1,v4),(2,v16))
v8=get('ss8.json')['log'];v32=combine((1,T(v8)),(-1,v8));v44=T(v11);v64=combine((1,T(v16)),(-1,v4))
old=get('known_support_logs.json');assert old['-32']==v32
changes={str(D):sum(x!=y for x,y in zip(old[str(D)],v,strict=True)) for D,v in [(-44,v44),(-64,v64)]}
assert changes=={'-44':228,'-64':228}
v23=old['-23'];R=combine((2,v23),(2,v32),(2,v44))
out=dict(Y32=v32,Y44=v44,Y64=v64,F12_minus_O48=R,changes=changes,phi2_verified=True,T2_Y4_relation=True)
save('transport_verified.json',out)
print('PASS independent T2 transports',changes,flush=True)
