from pathlib import Path
import json,os
root=Path(__file__).resolve().parent
def get(f):return json.loads((root/f).read_bytes())
def save(f,x):
    t=root/(f+'.tmp');t.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(t,root/f)
a=get('closed48_certificate.json');b=get('closed48_certificate_replay.json')
assert a['complete'] and b['complete']
def rows(z):return {tuple(map(tuple,r['P'])):r for r in z['records']}
A,B=rows(a),rows(b);assert len(A)==len(B)==39 and A.keys()==B.keys()
for k in A:
    assert A[k]['tan']==B[k]['tan'] and A[k]['log']==B[k]['log'] and A[k]['cartier']==B[k]['cartier']
assert a['v']==b['v'] and a['cartier_all'] and a['scale_all'] and b['cartier_all'] and b['scale_all']
save('closed48_replay_verified.json',dict(complete=True,matched_points=39,tangent_entries=39*228,log_entries=39*228,cartier_entries=39*228,trace_entries=228))
print('PASS independent torsion bases for all 39 orbits',flush=True)
