default(realprecision,100);
p=73; N=p^2;
logtime(msg)=write("dump.log",msg," ",gettime());
hit(n,U)={my(e=denominator(U),M=e*U);write(Str("matrix",n,".txt"),e);write(Str("matrix",n,".txt"),Vec(Vec(M)));logtime([n,matsize(U),logint(e,10),logint(vecmax(abs(Vec(concat(Vec(M))))),10)])};
W=msinit(N,2,1);logtime("msinit");

fr=msatkinlehner(W,N);logtime("fr");
hit(0,fr);print("dimensions ",matsize(fr)," trace ",trace(fr));
dump(l)={my(H=mshecke(W,l)); hit(l,H)};
dump(7);
dump(13);
dump(2);
dump(3);
dump(5);
dump(73);


forprime(l=11,72,if(l!=13,dump(l)));
print("END");
quit;

