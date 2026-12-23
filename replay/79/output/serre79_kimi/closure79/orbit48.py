from axis_driver79 import *
def inv2(M):return tuple(int(x*pow(det(M),-1,p)%p) for x in (M[3],-M[1],-M[2],M[0]))
def main():
    h,m=factor_for(-48)[0];assert m==1
    K,R,j,delta,U,V,ep,info,mat=setup(-48,h,0,0)
    F=mat(lambda P:tuple(x.frobenius(2) for x in P));H=info['H']
    assert sq(F)==I and det(F)==1 and mm(H,F)==mm(F,H)
    lookup={J:i for i,J in enumerate(info['marks']['O'])};perm=[]
    for J in info['marks']['O']:
        M=normJ(mm(mm(F,J),inv2(F)));assert M in lookup;perm.append(lookup[M])
    seen=set();cycles=[]
    for i in range(len(perm)):
        if i in seen:continue
        c=[];j=i
        while j not in seen:seen.add(j);c.append(j);j=perm[j]
        cycles.append(c)
    out=dict(D=-48,Frob2=F,frobenius_square=1,commutes_with_H=True,permutation=perm,cycles=cycles,orbit_lengths=sorted(map(len,cycles)),outer_count=len(perm))
    save('orbit48.json',out)
    print('F',F,'cycles',cycles,flush=True)
    print('PASS complete outer Frobenius permutation',flush=True)
if __name__=='__main__':main()
