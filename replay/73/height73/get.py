"""Read only this revision. Validate every source blob against the pinned tree."""
import ast,hashlib,pathlib,subprocess,concurrent.futures
rev='e713c3ff48163c4f59357b260868720b4204297b'
repo='huiminZheng-collab/serre-uniformity-cartan'
p=pathlib.Path
lines=p("logs/tree.log").read_text().splitlines()
assert lines[0]==rev
want={name:(size,sha) for name,size,sha in map(ast.literal_eval,lines[1:])}
def save(name,data):
    assert '..' not in name and name.startswith(('level73/','papers/tex/71/'))
    target=p('source')/name
    assert (len(data),hashlib.sha1(('blob %d\0'%len(data)).encode()+data).hexdigest())==want[name]
    target.parent.mkdir(exist_ok=True,parents=True)
    target.write_bytes(data)
def get(name):
    f=p('source')/name
    if f.exists():
        data=f.read_bytes()
        assert (len(data),hashlib.sha1(('blob %d\0'%len(data)).encode()+data).hexdigest())==want[name]
    else: save(name,subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','45',f'https://raw.githubusercontent.com/{repo}/{rev}/{name}']))
    return name
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        for name in pool.map(get,sorted(want,key=lambda x:('matrix' in x,x))): print(name,flush=True)
    print('verified',len(want),rev)
