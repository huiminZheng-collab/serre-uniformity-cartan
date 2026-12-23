#include <algorithm>
#include <cstdint>
#include <cassert>
// Deterministic modular Gaussian elimination. Input reduced into [0,292].
extern "C" int eliminate(int *x,int r,int c,int w,int *piv,int back){
    int d=0;
    for(int j=0;j<w && d<r;j++){
        int i=d;
        while(i<r&&!x[i*c+j])i++;
        if(i==r)continue;
        int* u=x+d*c;
        if(i!=d)for(int k=j;k<c;k++)std::swap(x[i*c+k],u[k]);
        int y=1;while(y*u[j]%293!=1)y++;
        for(int k=j;k<c;k++)u[k]=u[k]*y%293;
        for(i=back?0:d+1;i<r;i++){
            if(i==d)continue;
            int* __restrict v=x+i*c;
            const int a=293-v[j];
            if(a==293)continue;
            for(int k=j;k<c;k++)v[k]=(v[k]+a*u[k])%293;
        }
        piv[d++]=j;
    }
    return d;
}
