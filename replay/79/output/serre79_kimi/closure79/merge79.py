from pathlib import Path
import json,os
here=Path(__file__).resolve().parent
def get(f):return json.loads((here/f).read_bytes())
def save(f,x):
    tmp=here/(f+'.tmp');tmp.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(tmp,here/f)
out=get('tangents.json')
for D in (-8,-19,-163):
    z=get(f'ss{-D}.json');assert z['D']==D
    out[str(D)]=dict(j=z['j'],point=z['point'],tangent=z['tangent'],local_row=next(r['row'] for r in get('../local79/final_points.json')['points'] if r['D']==D),indices=[12,14,16],supersingular_terms=318)
assert len(out)==7
save('tangents.json',out)
save('stage_centers.json',dict(stage='all_centers',discriminants=sorted(map(int,out)),count=7,special_depth={"-4":2},supersingular=[-8,-19,-163]))
print('PASS seven marked centers merged',flush=True)
