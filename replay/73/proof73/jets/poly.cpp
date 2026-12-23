#include <gmp.h>
#include <cstdint>
extern "C" void product(uint64_t *x, uint64_t *y, int n, uint64_t *z){
    mpz_t X,Y;
    mpz_inits(X,Y,nullptr);
    mpz_import(X,n,-1,8,0,0,x);
    mpz_import(Y,n,-1,8,0,0,y);
    mpz_mul(X,X,Y);
    mpz_fdiv_r_2exp(X,X,64*n);
    mpz_export(z,nullptr,-1,8,0,0,X);
    mpz_clears(X,Y,nullptr);
}
