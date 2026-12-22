\\ Direct checks at primes 43, 61 and 67. All arithmetic is exact.
p=73;
step(H,F)={my(V=subst(polresultant(H,F,x),y,x));if(pollead(V)<0,V=-V);if(pollead(V)!=1,error("not monic"));return(V)};
check(k,A,B,h)={my(F=factor(A*Mod(1,p)),Bbar=B*Mod(1,p),n=0,r=valuation(polresultant(A,B,x),p),s,t);for(i=1,matsize(F)[1],s=F[i,1];t=valuation(Bbar,s);n+=poldegree(s)*F[i,2]*t);print(k," degrees ",[poldegree(A),poldegree(B)]," total v73 ",r," coincident mod 73 ",n," length ",r-n);if(r-n!=h,error("wrong horizontal length"))};
T2=polmodular(2,0,x,y);T3=polmodular(3,0,x,y);
A0=polclass(-43);B0=polclass(-31);C0=polclass(-83);
B1=step(B0,T2);C1=step(C0,T2);C2=step(C1,T2)/C0^2;
A43=step(A0,polmodular(43,0,x,y));
check(86,A43,C1,1);check(172,A43,C2,0);
A61=step(A0,polmodular(61,0,x,y));
check(61,A61,B0,1);check(122,A61,B1,2);check(183,A61,step(B0,T3),0);
B67=step(B0,polmodular(67,0,x,y));
check(67,B67,C0,2);check(134,B67,C1,4);check(201,B67,step(C0,T3),4);
print("PASS");
quit

