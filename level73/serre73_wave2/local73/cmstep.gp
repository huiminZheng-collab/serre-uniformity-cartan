\\ For the class-number-one field D=-43 and prime l not ramified,
\\ horizontal isogenies yield 1+kronecker(-43,l) copies of the base point.
p=73;
step(H,F)={my(V=subst(polresultant(H,F,x),y,x));if(pollead(V)<0,V=-V);if(pollead(V)!=1,error("not monic"));return(V)};
check(k,A,B,h)={my(F=factor(A*Mod(1,p)),Bbar=B*Mod(1,p),n=0,r=valuation(polresultant(A,B,x),p),s,t);for(i=1,matsize(F)[1],s=F[i,1];t=valuation(Bbar,s);n+=poldegree(s)*F[i,2]*t);print(k," degrees ",[poldegree(A),poldegree(B)]," total v73 ",r," coincident mod 73 ",n," length ",r-n);if(r-n!=h,error("wrong horizontal length"))};
A(l)={my(H=polclass(-43*l^2)*polclass(-43)^(1+kronecker(-43,l)));if(poldegree(H)!=l+1,error("degree"));return(H)};
check(206,A(103),step(polclass(-31),polmodular(2,0,x,y)),1);
check(131,A(131),polclass(-83),0);
print("PASS");
quit

