"""Assemble from a fixed mathematical allowlist. Can be rerun from the unpacked archive."""
from pathlib import Path
import hashlib,sys,subprocess,zipfile,re,os,platform,tempfile,time
if not __debug__:raise RuntimeError('Use Python without -O')
home=Path(__file__).resolve().parent
root=home.parent
dest=root/'serre79_offline'
D=home.name
K='serre79_kimi/'
C=K+'closure79/'
R=K+'rank79/'
A=K+'third_kind79/'
M='codex_1722/main79/'
def files():
    fs=set()
    def add(parent,names):
        for name in names.split():fs.add(parent+name)
    add(D+'/', 'rank.py rank.out angles.py angles.out angles.json tate.py tate.out coordinates.md verify79.py verify79.out bundle.py')
    for opt in ['README.md','bundle.md']:
        if (home/opt).is_file():fs.add(D+'/'+opt)
    add(D+'/descent/','arm79.py arm79.out README.md regen.py regen.out verify.py verify.out psi3_1423.txt psi3_317.txt')
    add(D+'/forms/','angular.py angular.out README.md recheck.py recheck.out small.py small.out extra.out ord.out')
    add(D+'/height/','README.md Recount.cs findbasis.py fresh11_67.txt fresh4_11.txt fresh4_67.txt recount.out run.ps1 theta.out verify.py verify.out')
    add('serre79_codex/','psi5_317.txt psi5_1423.txt')
    add('serre73_wave2/logs/','phi.py')
    add('serre73_unconditional_review/','SPLITTING.md SEPARATION.md height.md')
    add('gemini_general_lemmas_1223/lemma1_discs/','discs_theorems_en.tex')
    add('serre_paper_1223/repo/papers/tex/v3/','app_geometry.tex')
    add(K+'local79/','table317.txt final_points.json')
    add(K+'rational_outer79/','rational_outer79.py')
    add(R,'integral79.json old79.out old79.gp make_matrix79.gp dimensions79.gp matrix0.txt matrix317.txt')
    for n in range(2,301):
        if n!=79 and all(n%j for j in range(2,n)):fs.add((R if n<79 else C)+f'matrix{n}.txt')
    add(C,'T2.json T3.json T7.json T317.json hecke_indices.json basis.json powers.json sums.json tangents.json beta.json chosen.json cusp1.bin phi.json phi_rat.json brandt.out h11_67.out h4_11.out h4_67.out')
    add(C,'forms79.py plans79.py core79.py points79.py direct79.py symbols79.py axis_driver79.py axis79.py scale79.py sscenter79.py jmap79.py outer_log79.py closed_log48.py packets79.py')
    add(C,'ss8.json ss19.json ss163.json logs/-4_143.json logs/-11_200.json logs/-16_294.json logs/-67_84.json closed48_certificate.json inners.json centers.json cases.json j0.json')
    add(A,'core.py fixed.py chain_axes.py ordinary64.py raw.json cartier_correction.json f12_certificates.json')
    for i in range(1,40):add(A,f'cusps/cusp{i}.bin normalized/cusp{i}.json')
    add(M,'O8.json part.py outer8.py residue.py review.py rank79.json nu2.json nu4.json nu16.json')
    for b in ['O8','O16','O64','Y55']:add(M+b+'/','raw.json normalized.json')
    add('codex_1722/agent79/','axes55.py outer16.py log16.py O16_certificate.json O16_points.json points55.json')
    add('codex_1652/agent79/','support20.py O64_certificate.json')
    for n in sorted(fs):
        f=root/n
        assert f.resolve().is_relative_to(root) and f.is_file(),n
        yield n
def digest(b):return hashlib.sha256(b).hexdigest()
def pack():
    dest.mkdir(exist_ok=True)
    z=dest/'serre79-replay.zip'
    manifest=[]
    size=0
    def write(f,data):
        info=zipfile.ZipInfo(f,date_time=(2026,12,23,0,0,0))
        info.create_system=3
        info.external_attr=0o100644<<16
        archive.writestr(info,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=5)
    with zipfile.ZipFile(z.with_suffix('.tmp'),'w') as archive:
        for n in files():
            b=(root/n).read_bytes()
            if n!=D+'/bundle.py' and not n.endswith('.bin') and re.search(rb'(?i)(?:[a-z]:[/\\]+Users[/\\]|/home/|/Users/|@[A-Z0-9.-]+\.[A-Z]{2,}(?![A-Z0-9_(])|BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY|ghp_[a-zA-Z0-9]{30}|sk-[a-zA-Z0-9]{33})',b):
                raise RuntimeError('review excluded metadata in '+n)
            name='output/'+n
            size+=len(b)
            write(name,b)
            manifest.append(digest(b)+'  '+name+'\n')
        write('SHA256SUMS.txt',''.join(manifest).encode())
    z.with_suffix('.tmp').replace(z)
    sha=digest(z.read_bytes())+'  '+z.name
    z.with_suffix('.sha256').write_text(sha+'\n',encoding='ascii')
    print('payload',len(manifest),'files',size,'bytes; compressed',z.stat().st_size,flush=True)
    print(sha,flush=True)
    return z
def check(folder):
    for line in (folder/'SHA256SUMS.txt').read_text(encoding='ascii').splitlines():
        h,n=line.split('  ')
        f=folder/n
        assert f.resolve().is_relative_to(folder) and digest(f.read_bytes())==h,n
def replay(folder,targets):
    base=folder/'output'/D
    check(folder)
    print('PASS manifest',flush=True)
    env=os.environ.copy()
    for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):env[key]='1'
    for job in targets:
        start=time.monotonic()
        cmd=job.split()
        print('CHECK',job,flush=True)
        before=(base/'angles.json').read_bytes()
        r=subprocess.run([sys.executable,'-B','-E','-X','utf8',*cmd],cwd=base,env=env,capture_output=True,encoding='utf8')
        if r.returncode:raise RuntimeError(str(r.returncode)+' '+r.stdout[-300:]+'\n'+r.stderr.replace(str(folder),'.'))
        if cmd[0]=='angles.py':
            after=(base/'angles.json').read_bytes()
            assert before.replace(b'\r\n',b'\n')==after.replace(b'\r\n',b'\n')
            if before!=after:(base/'angles.json').write_bytes(before)
        print('PASS',job,'%.1f seconds'%(time.monotonic()-start),r.stdout.strip().splitlines()[-1],flush=True)
    check(folder)
    print('PASS manifest after replay',flush=True)
def o16():
    """Run the unchanged O16 verification via FLINT FQ with the original field coordinates."""
    import flint,runpy
    raw=flint.fq_default_ctx
    def same_field(*args,**kwargs):
        if kwargs.get('fq_type')=='FQ_NMOD':
            if 'modulus' not in kwargs:
                kwargs['modulus']=raw(*args,**kwargs).modulus()
            kwargs['fq_type']='FQ'
            print('FQ with original defining polynomial',kwargs['modulus'],flush=True)
        return raw(*args,**kwargs)
    flint.fq_default_ctx=same_field
    path=home/'forms'/'small.py'
    sys.argv=[str(path),'16']
    runpy.run_path(str(path),run_name='__main__')
if __name__=='__main__':
    quick=['verify79.py','descent/arm79.py','height/verify.py','angles.py','forms/angular.py','descent/verify.py','rank.py']
    heavy=['forms/recheck.py','tate.py','forms/small.py 8 4','forms/small.py rest','bundle.py --o16']
    if '--o16' in sys.argv:
        o16()
    elif '--local' in sys.argv:
        replay(root.parent,quick+(heavy if '--extended' in sys.argv else []))
    else:
        archive=pack()
        if '--test' in sys.argv or '--extended' in sys.argv:
            s=Path(tempfile.mkdtemp(prefix='extract-',dir=dest))
            print('extract',s.name,flush=True)
            with zipfile.ZipFile(archive) as z:z.extractall(s)
            replay(s,quick+(heavy if '--extended' in sys.argv else []))


