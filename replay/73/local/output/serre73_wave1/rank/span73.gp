default(realprecision,100);
p=73; N=p^2;
logtime(msg)=write("dump.log",msg," ",gettime());
hit(n,U)={my(e=denominator(U),M=e*U);write(Str("matrix",n,".txt"),e);write(Str("matrix",n,".txt"),Vec(Vec(M)));logtime([n,matsize(U),logint(e,10),logint(vecmax(abs(Vec(concat(Vec(M))))),10)])};
W=msinit(N,2,1);logtime("msinit");
dump73(n)={my(H=mshecke(W,n)); hit(n,H); print(n," OK")};
forprime(l=79,229,dump73(l));
print("END");
quit
