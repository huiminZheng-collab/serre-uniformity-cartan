from points79 import *
from cmcases79 import modeltrace
from flint import nmod_poly
D=-23
def main():
    H=read(root/'support_packets.json')[str(D)]['class_polynomial']
    P=nmod_poly(H,q);roots=[j for j in range(q) if int(P(j))==0];assert len(roots)==3
    fac=[];rows=[]
    for j in roots:
        t=modeltrace(j,D);assert t and (t*t-4*q)%D==0
        h=[-j%q,1];fac.append([h,t]);rows.append([j,row(D,h,t)[1]])
    save('cases_aux.json',[[D,1,-1,H,fac]])
    save('inners.json',{str(D):rows})
    save('stage_aux23_points.json',dict(stage='auxiliary_points',D=D,roots=roots,count=3))
    print('PASS three rational -23 projective points',flush=True)
if __name__=='__main__':main()
