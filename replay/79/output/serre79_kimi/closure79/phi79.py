from pathlib import Path
import importlib.util,json,os,sys
here=Path(__file__).resolve().parent
source=here.parents[1]/'serre73_wave2'/'logs'/'phi.py'
spec=importlib.util.spec_from_file_location('phi_algorithm73_readonly',source)
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
def save(name,obj):
    tmp=here/(name+'.tmp');tmp.write_text(json.dumps(obj,separators=(',',':')),encoding='ascii');os.replace(tmp,here/name)
def main():
    G,S=mod.discover(317);mod.note('reduced degrees',G.degree(),S.degree())
    A=mod.materialize(317,G,S)
    save('phi.json',A);save('phi_rat.json',[list(map(int,X.coeffs())) for X in (G,S)])
    mod.note('table written',317)
    mod.certify(317,G,S)
    save('stage_phi.json',dict(stage='modular_polynomial',q=317,certificate='full Laurent identity',source_sha256=__import__('hashlib').sha256(source.read_bytes()).hexdigest()))
    mod.note('PASS')
if __name__=='__main__':main()
