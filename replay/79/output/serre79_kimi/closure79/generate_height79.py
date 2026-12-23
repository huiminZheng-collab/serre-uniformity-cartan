from pathlib import Path
import os,shutil,subprocess,sys
here=Path(__file__).resolve().parent;rankdir=here.parent/'rank79'
def main(indices):
    gp=shutil.which('gp') or shutil.which('gp.exe');assert gp
    env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for n in indices:
        out=here/f'matrix{n}.txt'
        if out.exists():print(n,'already complete',flush=True);continue
        tmp=here/f'matrix{n}.txt.tmp';tmp.unlink(missing_ok=True)
        env['RANK79_N']=str(n);env['RANK79_TARGET']=str(tmp)
        with (here/f'matrix{n}.out').open('w') as stdout,(here/f'matrix{n}.err').open('w') as stderr:
            run=subprocess.run([gp,'-q','-f','-s','512M',str(rankdir/'make_matrix79.gp')],cwd=here,env=env,stdout=stdout,stderr=stderr)
        if run.returncode:raise RuntimeError(f'operator {n} failed')
        if 'END' not in (here/f'matrix{n}.out').read_text():raise RuntimeError(f'operator {n} incomplete')
        assert not (here/f'matrix{n}.err').read_bytes()
        os.replace(tmp,out);print(n,'complete',flush=True)
if __name__=='__main__':
    wanted=[n for n in range(83,300) if all(n%i for i in range(2,int(n**0.5)+1))]
    main([int(x) for x in sys.argv[1:]] or wanted)
