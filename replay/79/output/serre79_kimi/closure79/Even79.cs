// D1=-4 or -8, write x=2*z. Variable x in this program is z; M=d*n^2-z^2. Two signs, w1*w2/8=1 or 1/2.
using System;
using System.Collections.Generic;
using System.IO;
using System.Numerics;
public class Even79
{
    const int q=317, p=79, limit=300;
    int maxP;
    struct Root { public int r; public long inv; public int t; }
    int b,unit;
    long D;
    int[] ch1, ch2;
    Root[] roots;
    int rt;
    int[] fq = new int[q*q];
    public Even79(int a,int d)
    {
        if(a!=4 && a!=8) throw new Exception("first discriminant"); b=d; D=(a/4)*d;unit=(a==4?2:1);
        long maxn=(long)q*q*limit; maxP=(int)(maxn*Math.Sqrt(D)/p)+2;
        ch1=a==4?new int[]{0,1,0,-1}:new int[]{0,1,0,1,0,-1,0,-1}; ch2=Chars(d);
        for(int i=1;i<q*q;i++) fq[i]=(int)((Power(i,q-1,q*q)-1)/q);
        for(int i=1;i<p*p;i++) if((i*i-D)%(p*p)==0) {rt=i;break;}
        if(rt==0) throw new Exception("no 79-adic root");
        List<Root> l=new List<Root>();
        var cmp=new bool[maxP+1];
        for(int r=3;r<=maxP;r+=2) if(!cmp[r]) {
            if((long)r*r <= maxP)
                for(int i=r*r;i<=maxP;i+=2*r) cmp[i]=true;
            if(r==p) continue;
            int split=ch1[r%a]*ch2[r%d];
            if(split<0 && r>limit && r!=q) continue;
            int t=split>0 ? Sqrt(D,r) : split;
            l.Add(new Root{r=r,inv=Power(p*p,r-2,r),t=t});
        }
        roots=l.ToArray();
    }
    static void Fill<T>(T[] a,T x){for(int i=0;i<a.Length;i++)a[i]=x;}
    static int[] Chars(int d) {
        var a=new int[d];Fill(a,1);
        for(int r=3;r<=d;r+=2) if(d%r==0) {
            bool isPrime=true;
            for(int k=3;k*k<=r;k+=2) if(r%k==0) {isPrime=false;break;}
            if(!isPrime)continue;
            var qr=new int[r];Fill(qr,-1);qr[0]=0;
            for(int t=1;t<r;t++) qr[t*t%r]=1;
            for(int i=0;i<d;i++) a[i]*=qr[i%r];
        }
        return a;
    }
    static long Power(long a,long k,long r) {
        long m=1;
        while(k!=0) {if((k&1)==1)m=m*a%r;k>>=1;a=a*a%r;}
        return m;
    }
    static int Sqrt(long a,int r) {
        long v=r-1;int s=0;
        while((v&1)==0){s++;v>>=1;}
        long x=Power(a,(v+1)/2,r);
        if(s>1) {
            long z=2;while(Power(z,(r-1)/2,r)==1) z++;
            long u=Power(a,v,r),t=Power(z,v,r);
            while(u!=1){
                long w=u;int k=0;
                while(w!=1){k++;w=w*w%r;}
                long fac=Power(t,1L<<(s-k-1),r);
                x=x*fac%r;t=fac*fac%r;u=u*t%r;s=k;
            }
        }
        if((x*x-a)%r!=0)throw new Exception("sqrt");
        return (int)x;
    }
    static void Weight(long prime,int exp,ref int count,ref int single,int[] a,int[] z,int m2,int[] fq,int common) {
        int sign=a[prime%a.Length],other=z[prime%m2];
        if(sign*other==-1) {if((exp&1)!=0)throw new Exception("inert norm");count=count*(1+exp/2)%q;return;}
        if(sign*other==0){sign+=other;common=0;}
        if(common<0 || common>exp/2) throw new Exception("common");
        if(sign==1) {count=count*(1+common)*(1+exp-common)%q; return;}
        if(prime==q)throw new Exception("bad q");
        if((common&1)==1){
            if(single>=0){count=0;return;}single=fq[prime%(q*q)]*((common+1)/2);
        }
        if(((exp-common)&1)==1){
            if(single>=0){count=0;return;}single=fq[prime%(q*q)]*((exp-common+1)/2);
        }
    }
    static int Common(int n,long x,int r) {
        if(n%r!=0)return 0;
        long y=x;int k=0;
        while(n%r==0 && y%r==0){n/=r;y/=r;k++;}
        return k;
    }
    long Part(int n,int sx) {
        const long gap=p*p;
        long x0=(long)n*sx%(p*p);
        
        BigInteger high=(BigInteger)D*n*n;
        long up=(long)Math.Sqrt((double)high);
        
        while((BigInteger)up*up>=high) up--;
        while((BigInteger)(up+1)*(up+1)<high) up++;
        if(up<x0)return 0;
        int length=(int)((up-x0)/gap+1);
        var val=new long[length];var R=new int[length];var single=new int[length];
        Fill(R,1);Fill(single,-1);
        BigInteger m0=high-(BigInteger)x0*x0;
        if(m0%(p*p)!=0)throw new Exception("wrong residue");
        long running=checked((long)(m0/(p*p)));
        for(int i=0;i<length;i++){
            long x=x0+gap*i;
            long y=running; running-=2*x+p*p;
            if(y<=0)throw new Exception("lower endpoint");
            if((y&1)==0){
                int e=0;while((y&1)==0){e++;y>>=1;}
                Weight(2,e,ref R[i],ref single[i],ch1,ch2,b,fq,Common(n,(long)x,2));
            }
            if(y%p==0){
                int e=0;while(y%p==0){e++;y/=p;}
                // At 79 divide m_x by 79^2 first. The remaining length (e+1)/2 is (b(x)-1)/2.
                Weight(p,e,ref R[i],ref single[i],ch1,ch2,b,fq,0);
            }
            val[i]=y;
        }
        if(running>=0)throw new Exception("upper endpoint");
        long bound=(long)((high-1)/(p*p));
        if(bound>(long)maxP*maxP)throw new Exception("increase bound");
        foreach(Root a in roots){
            int r=a.r;if((long)r*r>bound)break;
            if(a.t<0 && n%r!=0)continue;
            long xx=a.t<0?0:((long)n*a.t)%r;
            for(int sign=1; sign>=(xx==0?1:-1);sign-=2){
                int start=(int)((xx*sign-x0)*a.inv%r);
                if(start<0)start+=r;
                for(int i=start;i<length;i+=r){
                    if(R[i]==0)continue;
                    long y=val[i]; if(y%r!=0)throw new Exception("sieve");
                    int e=0;do{y/=r;e++;}while(y%r==0);
                    val[i]=y;
                    Weight(r,e,ref R[i],ref single[i],ch1,ch2,b,fq,Common(n,x0+gap*i,r));
                }
            }
        }
        long total=0;
        for(int i=0;i<length;i++)if(R[i]!=0){
            long r=val[i];
            if(r>1)Weight(r,1,ref R[i],ref single[i],ch1,ch2,b,fq,0);
            if(R[i]!=0 && single[i]<0)throw new Exception("product formula");
            total+=R[i]*single[i];
        }
        return total%q;
    }
    int Eval(int n){return (int)((unit*Part(n,rt)+unit*Part(n,p*p-rt))%q);}
    public void Run(string path){
        string tmp=path+".tmp";
        using(var f=new StreamWriter(tmp)) {
            for(int m=2; m<=limit; m++) {
                int t=(int)Math.Sqrt(m);if(t*t==m || m%p==0 || m%q==0)continue;
                int x=Eval(m), y=Eval(m*q), z=Eval(m*q*q);
                f.WriteLine(string.Format("{0} {1} {2} {3} {4}",m,x,y,z,(x-2*y+z+2*q)%q));
                f.Flush();
            }
        }
        if(File.Exists(path)) File.Replace(tmp,path,null); else File.Move(tmp,path);
    }
}
