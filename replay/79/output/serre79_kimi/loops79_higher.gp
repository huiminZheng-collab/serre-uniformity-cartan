default(parisizemax,256000000);
q=317;J=[143,75,200,294,11,75,84];D=[-4,-8,-11,-16,-19,-67,-163];
check(n)={my(A=polmodular(n,0,x,y),B=subst(A,y,x),v);
 v=vector(#J,i,lift(subst(B,x,Mod(J[i],q))));
 print("self",n,v);};
check(11);check(13);check(17);check(19);
print("END");
quit
