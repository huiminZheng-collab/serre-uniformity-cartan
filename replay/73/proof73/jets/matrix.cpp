#include <algorithm>
#include <cstdint>
using namespace std;
extern "C" int elim(int *A,int m,int n,int stop,int *piv){
 int r=0;
 for(int j=0;j<stop&&r<m;j++){
  int k=r;while(k<m&&!A[k*n+j])k++;if(k==m)continue;
  piv[r]=j;
  int *u=A+r*n;
  if(k!=r)swap_ranges(u+j,u+n,A+k*n+j);
  int s=1;while(u[j]*s%293!=1)s++;
  for(int i=j;i<n;i++)u[i]=u[i]*s%293;
  for(int l=0;l<m;l++)if(l!=r&&A[l*n+j]){
   int *v=A+l*n;
   int t=293-v[j];
   #pragma GCC ivdep
   for(int i=j;i<n;i++)v[i]=(v[i]+u[i]*t)%293;
  }
  r++;
 }
 return r;
}
extern "C" void expand(const int *A,int *series){
 constexpr int d=228,h=d*2,s=3*h;
 // series[t] is all real coordinates followed by all imaginary ones.
 for(int n=2;n<=294;n++){
  int sums[s]={0};
  for(int j=1;j<n;j++)for(int b=1;b<=3;b++){
   int a=series[j*h+b],c=series[j*h+d+b];
   int *y=series+(n-j)*h,*v=sums+(b-1)*h;
   for(int k=0;k<d;k++){
    v[k]+=a*y[k]+2*c*y[d+k];
    v[d+k]+=a*y[d+k]+c*y[k];
   }
  }
  for(auto &x:sums)x%=293;
  int *v=series+n*h;
  for(int k=0;k<h;k++){
   int a=0;
   for(int j=0;j<s;j++)a+=sums[j]*A[k*s+j];
   v[k]=a%293;
  }
 }
}
