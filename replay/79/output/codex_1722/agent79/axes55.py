from pathlib import Path
import os,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
here=Path(__file__).resolve().parent
origin=here.parents[1]/'serre79_kimi'
sys.path.insert(0,str(origin/'third_kind79'))
import core,chain_axes as ca
from axis79 import tr,det,sq,mm,normJ,model,raw_step,finish_iso,flat
from axis_driver79 import factor_for
def axis(h,index):
    K,R,j,delta,U,V,ep,matrix = ca.initial(-55,h,0)
    A,B=model(j,delta,-55)
    x=R.gen()
    records=[]
    done=0
    def descend(a,b,lift,keys):
        nonlocal done
        if len(keys)<4:
            roots=(x**3+a*x+b).roots()
            assert len(roots)==3
            for v,_ in roots:
                c,d,step=raw_step(a,b,(v,),2)
                descend(c,d,lambda P,g=lift,F=step:F(g(P)),keys+[flat(v)])
            return
        done+=1
        if a**3*B*B!=A**3*b*b:return
        endo=finish_iso(A,B,a,b,lift)
        M=matrix(endo)
        assert det(M)==16 and min(tr(M),79-tr(M))<=8
        if tr(M) not in (3,76):return
        if tr(M)==76:M=tuple(-v%79 for v in M)
        H=tuple((2*u-3*v)%79 for u,v in zip(M,(1,0,0,1)))
        assert sq(H)==(24,0,0,24) and tr(H)==0
        records.append(dict(M=M,H=H,keys=keys))
    descend(A,B,lambda P:P,[])
    core.note('paths',done,'hits',records)
    assert done==81 and len(records)==2 and records[0]['H']==tuple(-v%79 for v in records[1]['H'])
    H=records[0]['H']
    mu=next(i for i in range(1,79) if (24*i*i-3)%79==0)
    J=normJ(tuple(v*mu%79 for v in H))
    assert mm(J,H)==mm(H,J) and sq(J)==(3,0,0,3)
    info=dict(D=-55,n=16,cmtrace=3,class_factor=h, frobenius_trace=0,
              j=flat(j),delta=flat(delta),U=list(map(flat,U)),V=list(map(flat,V)),
              pair=ep,H=H,marks={'Y':[J],'O':[]},degree=K.degree(),paths=records)
    (here/f'axis_55_{index}.json').write_text(json.dumps(info))
    core.note('axis',index,J)
    return K,R,j,delta,U,V,ep,info
if __name__=='__main__':
    for i,(h,m) in enumerate(factor_for(-55)):
        axis(h,i)
