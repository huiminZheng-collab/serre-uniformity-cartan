default(realprecision,80);
plist=[2,3,5,7,11,13,17,19];
js=[141,48,212,61,88];
D=[-7,-11,-28,-43,-163];
test(l)={my(A=polmodular(l,0,x,y),B=subst(A,y,x));print(l," ",vector(#js,i,lift(subst(B,x,Mod(js[i],293)))))};
print("CM ",D);
for(i=1,#plist,test(plist[i]));
testpair(a,b)={my(A=polmodular(a,0,x,y),B=polmodular(b,0,x,y)); print(a*b," ",vector(#js,i,lift(polresultant(subst(A,x,Mod(js[i],293)),subst(B,x,Mod(js[i],293)),y))))};
testpair(2,3);testpair(2,5);testpair(2,7);testpair(3,5);
testpower(a)={my(A=polmodular(a,0,x,y),B=subst(A,x,z)); print(a^2," ",vector(#js,i,lift(polcoef(subst(polresultant(subst(A,x,Mod(js[i],293)),B,y),z,z+Mod(js[i],293)),a+1,z))))};
testpower(2);testpower(3);testpower(5);testpair(2,11);testpair(2,13);testpair(2,17);testpair(3,7);testpair(3,11);testpair(5,7);
for(i=1,3,d=[-43,-31,-83][i];H=polclass(d);print(d," polynomial ",H," at 73 ",factor(Mod(1,73)*H)," at 293 ",factor(Mod(1,293)*H)));
print("END");
quit
