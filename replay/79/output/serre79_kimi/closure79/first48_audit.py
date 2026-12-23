from pathlib import Path
import json,os
import numpy as np
import scale79 as geometric_scale
root=Path(__file__).resolve().parent;q=317
def get(f):return json.loads((root/f).read_bytes())
def save(f,x):
    t=root/(f+'.tmp');t.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(t,root/f)
z0,z1=get('closed48_open_roots.json');r=z0['rows'][0];s=z1['rows'][0];Rj=get('j0.json')
pivot=next(i for i,z in enumerate(r['P']) if any(z))
rho0,pred0=geometric_scale.chart(Rj,{tuple(map(tuple,r['P'])):z0['j']},pivot)
rho1,pred1=geometric_scale.chart(Rj,{tuple(map(tuple,s['P'])):z1['j']},pivot)
tan=(np.asarray(r['tan'])+np.asarray(s['tan']))%q
geo0=np.stack(pred0,axis=2)[0];geo1=np.stack(pred1,axis=2)[0];geo=(geo0+geo1)%q
car=(np.asarray(r['cartier'])+np.asarray(s['cartier']))%q
T=np.asarray(get('T317.json'),dtype=np.int64)
result={
 'raw_tan0_first':np.asarray(r['tan'])[:4].tolist(),'geo_tan0_first':geo0[:4].tolist(),
 'raw_tan1_first':np.asarray(s['tan'])[:4].tolist(),'geo_tan1_first':geo1[:4].tolist(),
 'trace_tan_first':tan[:4].tolist(),'trace_geo_first':geo[:4].tolist(),
 'scale0_pass':bool(np.array_equal(np.asarray(r['tan']),geo0)),
 'scale1_pass':bool(np.array_equal(np.asarray(s['tan']),geo1)),
 'scale_trace_pass':bool(np.array_equal(tan,geo)),
 'cartier_trace_pass':bool(np.array_equal((tan[:,0]@T)%q,car[:,0]) and np.array_equal((-tan[:,1]@T)%q,car[:,1])),
 'cartier_first':car[:4].tolist()}
save('first48_audit.json',result)
print(json.dumps(result,indent=2),flush=True)
