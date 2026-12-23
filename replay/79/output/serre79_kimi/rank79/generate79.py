"""Generate each level-79 modular-symbol operator as a resumable atomic job."""
from pathlib import Path
import os,shutil,subprocess,sys
here=Path(__file__).resolve().parent
def main(indices):
    gp=shutil.which('gp') or shutil.which('gp.exe')
    if not gp:raise RuntimeError('PARI/GP not found')
    env=os.environ.copy()
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for n in indices:
        out=here/f'matrix{n}.txt'
        if out.exists():
            print(n,'already complete',flush=True)
            continue
        tmp=here/f'matrix{n}.txt.tmp'
        tmp.unlink(missing_ok=True)
        env['RANK79_N']=str(n);env['RANK79_TARGET']=str(tmp)
        with (here/f'matrix{n}.out').open('w') as stdout,(here/f'matrix{n}.err').open('w') as stderr:
            run=subprocess.run([gp,'-q','-f','-s','512M','make_matrix79.gp'],cwd=here,env=env,stdout=stdout,stderr=stderr)
        if run.returncode:raise RuntimeError(f'operator {n} failed; see matrix{n}.err')
        if 'END' not in (here/f'matrix{n}.out').read_text():raise RuntimeError(f'operator {n} incomplete')
        os.replace(tmp,out)
        print(n,'complete',flush=True)
if __name__=='__main__':main([int(x) for x in sys.argv[1:]] or [0,5,7,317])
