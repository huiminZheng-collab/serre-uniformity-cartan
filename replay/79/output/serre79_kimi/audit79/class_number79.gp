CM=[-3,-4,-7,-8,-11,-12,-16,-19,-27,-28,-43,-67,-163];
D0=[-3,-4,-7,-8,-11,-3,-4,-19,-3,-7,-43,-67,-163];
F=[1,1,1,1,1,2,2,1,3,2,1,1,1];
J=[0,1728,-3375,8000,-32768,54000,287496,-884736,-12288000,16581375,-884736000,-147197952000,-262537412640768000];
inert=[];
for(i=1,#CM,d=CM[i];d0=D0[i];f=F[i];if(d != d0*f^2,error("order decomposition"));h=qfbclassno(d);h0=qfbclassno(d0);chi=kronecker(d0,79);if(h != 1 || h0 != 1 || abs(chi) != 1,error("class number or character"));fH=polclass(d);if(poldegree(fH) != 1 || fH != x-J[i],error("class polynomial"));if(chi == -1,inert=concat(inert,d));print("PARI_CM ",d," fundamental=",d0," conductor=",f," h0=",h0," h=",h," chi79=",chi," j=",J[i]," jmod79=",J[i]%79));
if(inert != [-4,-8,-11,-16,-19,-67,-163],error("inert list"));
print("PARI79_CM_PASS");
quit
