default(parisizemax,256000000);
q=317;
D=[-4,-8,-11,-16,-19,-67,-163];
J=[143,75,200,294,11,75,84];
print("CM",D,"j mod 317",J);
check(n)={my(A=polmodular(n,0,x,y),B=subst(A,y,x),v);
 v=vector(#J,i,lift(subst(B,x,Mod(J[i],q))));
 print("self",n,v);};
check(2);check(3);check(5);check(7);
paircheck(a,b)={my(A=polmodular(a,0,x,y),B=polmodular(b,0,x,y),v);
 v=vector(#J,i,lift(polresultant(subst(A,x,Mod(J[i],q)),subst(B,x,Mod(J[i],q)),y)));
 print("pair",a,b,v);};
paircheck(2,3);paircheck(2,5);paircheck(2,7);paircheck(3,5);paircheck(3,7);paircheck(5,7);
print("END");
quit
