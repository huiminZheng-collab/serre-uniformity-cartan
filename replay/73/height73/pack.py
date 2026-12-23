"""Pack and test the offline archive entirely under the working directory."""
from pathlib import Path
import sys,hashlib,zipfile,tempfile,subprocess,os
root=Path(__file__).resolve().parent
os.chdir(root)
out=Path('height73-offline.zip')
suffixes=['.cpp','.py','.sh']
excluded={out,Path('bad/cusps.bin'),Path('disc/ordinary2.log'),Path('disc/jets2.log'),Path('logs/archive.sha256'),Path('logs/clean.log'),Path('logs/extract.log')}
def files():
    for p in sorted(Path('.').rglob('*')):
        if p in excluded or '__pycache__' in p.parts or not p.is_file(): continue
        assert not p.is_symlink()
        with p.open('rb') as f:
            if f.read(4)==b'\x7fELF': continue
        yield p
def checksum(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n'
def pack():
    Path('logs/scripts.sha256').write_text(''.join(checksum(p) for p in files() if p.parts[0]!='source' and p.suffix in suffixes))
    with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in files(): z.write(p,'height73/'+str(p))
    Path('logs/archive.sha256').write_text(checksum(out))
    print(checksum(out).strip(),out.stat().st_size,flush=True)
def test(clean):
    logname='clean' if clean else 'extract'
    with tempfile.TemporaryDirectory(dir=root) as d,zipfile.ZipFile(out) as z:
        assert z.testzip() is None
        def include(s):
            p=Path(s)
            assert not p.is_absolute() and '..' not in p.parts and p.parts[0]=='height73'
            return (not clean or p.parts[1]=='source' or p.suffix in suffixes or
                    s in ('height73/logs/tree.log','height73/logs/outputs.sha256','height73/logs/scripts.sha256','height73/mixed/reference.log'))
        names=[s for s in z.namelist() if include(s)]
        print(logname, len(names),'of',len(z.namelist()),'files',flush=True)
        z.extractall(d,names)
        with open('logs/'+logname+'.log','wb') as stream:
            for cmd in [['sha256sum','--check','logs/scripts.sha256'],['bash','run.sh']+([] if clean else ['--quick'])]:
                subprocess.run(cmd,cwd=Path(d)/'height73',stdout=stream,stderr=subprocess.STDOUT,check=True)
    print(logname,'passed',flush=True)
if __name__=='__main__':
    pack()
    test(False)
    if '--clean' in sys.argv: test(True)
