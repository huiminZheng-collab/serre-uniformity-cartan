default(parisizemax,256000000);
q=317;J=[143,75,200,294,11,75,84];D=[-4,-8,-11,-16,-19,-67,-163];
check(n)={my(A=polmodular(n,0,x,y),B=subst(A,y,x),v);
 v=vector(#J,i,lift(subst(B,x,Mod(J[i],q))));
 print("cyclic self",n,v);
 if(v!=vector(#J),error("unexpected self-loop"));};
check(12);check(14);check(16);
print("END");
quit
