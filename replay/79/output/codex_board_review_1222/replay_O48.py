"""Change the torsion basis, then compare after matching normalized projective points."""
import test_O48 as m
import json, hashlib
if not __debug__:raise RuntimeError("enable assertions")
f=m.out/'O48_trial.json'
old=json.loads(f.read_bytes())
h,mul=m.factor_for(-48)[0];assert mul==1
env=m.setup(-48,h,0,0,seed=78311)[:8]
new=m.compute(env)
assert old['U']!=new['U'] and old['V']!=new['V']
def pairs(obj):
    return {tuple(map(tuple,r['P'])):(r['tan'],r['log']) for r in obj['rows']}
a,b=pairs(old),pairs(new)
assert len(a)==len(b)==39 and a.keys()==b.keys()
assert all(a[k][0]==b[k][0] for k in a)
assert all(a[k][1]==b[k][1] for k in a)
assert old['v']==new['v'] and len(old['v']['O'])==228
assert set(a).isdisjoint({tuple((x,-y%317) for x,y in z) for z in a})
print('PASS 39 distinct + 39 conjugates, matched all 39 tangents and 39 logarithms and the full 228-entry trace')
print('trial SHA256',hashlib.sha256(f.read_bytes()).hexdigest())
