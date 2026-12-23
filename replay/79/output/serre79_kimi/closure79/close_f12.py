from pathlib import Path
from flint import nmod_mat
import json,os
root=Path(__file__).resolve().parent
def get(f):return json.loads((root/f).read_bytes())
def save(f,x):
    t=root/(f+'.tmp');t.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(t,root/f)
cert=get('closed48_certificate.json');assert cert['complete'] and cert['cartier_all'] and cert['scale_all'] and cert['closed_points']==39
v48=[x[0] for x in cert['v']];assert len(v48)==228 and all(x[1]==0 for x in cert['v'])
res=get('fixed_residual_logs.json');base=res['12_minus_O-48'];v=[(a+b)%317 for a,b in zip(base,v48)]
save('vF12.json',dict(D=-48,closed_orbits=39,vO48=v48,vF12=v,cartier_verified_on_complete_orbits=True,scale_verified=True))
stage=get('stage_support_logs.json');stage['F12_logarithm_complete']=True;stage['F12_remaining']=[];save('stage_support_logs.json',stage)
print('PASS F12 logarithm; third-kind differential still pending',flush=True)
