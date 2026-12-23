\\ Exact j-line resultant minus number of matching special j-values.
\\ T_16 via the all-subgroup Hecke recursion T2*T2^e.
p=73;
step(H,F)={my(V=subst(polresultant(H,F,x),y,x));if(pollead(V)<0,V=-V);if(pollead(V)!=1,error("not monic"));return(V)};
check(A,B,h)={my(F=factor(A*Mod(1,p)),Bbar=B*Mod(1,p),n=0,r=valuation(polresultant(A,B,x),p),s,t);for(i=1,matsize(F)[1],s=F[i,1];t=valuation(Bbar,s);n+=poldegree(s)*F[i,2]*t);print("degrees ",[poldegree(A),poldegree(B)]," total v73 ",r," coincident mod 73 ",n," length ",r-n);if(r-n!=h,error("wrong horizontal length"))};
T2=polmodular(2,0,x,y);
T11=polmodular(11,0,x,y);
A0=polclass(-43);A1=step(A0,T2);
A2=step(A1,T2)/A0^2;
A3=step(A2,T2)/A1^2;
A4=step(A3,T2)/A2^2;
B=step(polclass(-83),T11);
if(vector(5,i,poldegree([A0,A1,A2,A3,A4][i]))!=[1,3,7,15,31],error("bad degrees"));
check(A0,B,0);check(A1,B,0);check(A2,B,0);check(A3,B,0);check(A4,B,2);
print("PASS");
quit

