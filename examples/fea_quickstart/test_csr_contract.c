#include "../../src/precon/lis_csr_validate_real64.h"
#include <assert.h>
#include <stdio.h>
static int valid(int n,int nz,const int *p,const int *j,const double *a,
                 enum lis_csr_symmetry sym,int rows)
{
    return lis_csr_validate_real64(n,nz,p,j,a,LIS_CSR_MAX_ROWS,
                                  LIS_CSR_MAX_NNZ,sym,rows);
}
int main(void)
{
    int p[]={0,2,3},j[]={0,1,1};double a[]={2,0,-3};
    assert(valid(2,3,p,j,a,LIS_CSR_GENERAL,0));
    assert(valid(2,3,p,j,a,LIS_CSR_SYMMETRIC_VALUES,0));
    assert(!valid(2,3,p,j,a,LIS_CSR_SYMMETRIC_STORAGE,0));
    a[1]=1;assert(!valid(2,3,p,j,a,LIS_CSR_SYMMETRIC_VALUES,0));
    assert(valid(2,3,p,j,a,LIS_CSR_GENERAL,0));
    a[1]=NAN;assert(!valid(2,3,p,j,a,LIS_CSR_GENERAL,0));a[1]=0;
    j[1]=0;assert(!valid(2,3,p,j,a,LIS_CSR_GENERAL,0));j[1]=1;
    j[1]=2;assert(!valid(2,3,p,j,a,LIS_CSR_GENERAL,0));j[1]=1;
    p[1]=4;assert(!valid(2,3,p,j,a,LIS_CSR_GENERAL,0));p[1]=2;
    int pp[]={0,1,1},jj[]={0};double aa[]={2};
    assert(valid(2,1,pp,jj,aa,LIS_CSR_SYMMETRIC_STORAGE,0));
    assert(!valid(2,1,pp,jj,aa,LIS_CSR_SYMMETRIC_STORAGE,1));
    assert(!valid(LIS_CSR_MAX_ROWS+1,1,pp,jj,aa,LIS_CSR_GENERAL,0));
    assert(!valid(2,LIS_CSR_MAX_NNZ+1,pp,jj,aa,LIS_CSR_GENERAL,0));
    int q[]={0,2,4},k[]={0,1,0,1};double b[]={2,.5,.5,-3};
    assert(valid(2,4,q,k,b,LIS_CSR_SYMMETRIC_STORAGE,1));
    b[2]=0;assert(!valid(2,4,q,k,b,LIS_CSR_SYMMETRIC_VALUES,0));
    puts("CSR_CONTRACT PASS 15 checks");return 0;
}
