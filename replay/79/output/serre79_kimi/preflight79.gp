p=79;
print("p",p);
for(n=1,20,if(kronecker(n,p)==-1,print("minimum nonsquare candidate",n);break));
H=sspol(p);
print("sspol",H);
print("factor",factor(H));
print("rational roots",polrootsmod(H,p));
print("j=0 supersingular",subst(H,variable(H),0)%p==0);
print("j=1728 supersingular",subst(H,variable(H),1728)%p==0);
D=[-3,-4,-7,-8,-11,-12,-16,-19,-27,-28,-43,-67,-163];
for(i=1,#D,d=D[i];print("CM",d,"inert",kronecker(d,p)==-1,"jmodp",polrootsmod(polclass(d),p)));
print("trace-zero marks expected: 1 commuting and",(p+1)/2,"anticommuting");
quit
