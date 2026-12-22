\\ Unmarked C_20 self-edges by a nonbacktracking two-step walk at 2,
\\ followed by a 5-edge. Keep repeated roots with their multiplicities.
q=293;
P=polmodular(2,0,x,y)*Mod(1,q);
Q=polmodular(5,0,x,y)*Mod(1,q);
R=polmodular(13,0,x,y)*Mod(1,q);
d=[-7,-11,-28,-43,-163];
check(i)={
  my(j=Mod(-polcoef(polclass(d[i]),0),q),a,b,c,u,r,s,t,w);
  a=subst(P,x,j);b=subst(Q,x,j);c=subst(R,x,j);
  u=polresultant(subst(a,y,x),P,x);
  if(u%(y-j)^3,error("wrong backtracking multiplicity"));
  u=u/(y-j)^3;
  if(poldegree(u)!=6 || pollead(u)!=1,error("wrong C4"));
  r=subst(a,y,j);s=subst(b,y,j);t=subst(c,y,j);
  w=polresultant(u,b,y);
  print(d[i]," j ",lift(j)," (Phi2,Phi5,Phi13,Res45) ",lift([r,s,t,w]));
  if(!w || (i>1 && !r) || (i!=2 && !s) || (i<=2 && !t),error("loop"));
};
for(i=1,5,check(i));
print("PASS");
quit
