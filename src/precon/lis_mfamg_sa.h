/* Smoothed-aggregation hierarchy shared by the native cycle and its private
 * device copy. Real FP64, 32-bit indices, no LIS types. LIS BSD license. */
#ifndef LIS_MFAMG_SA_H
#define LIS_MFAMG_SA_H
#define LIS_MFAMG_SA_MAX_LEVELS 16
/* nr x nc blocks of br x bc entries, block CSR, row-major blocks. */
typedef struct {
    int nr,nc,br,bc;
    int *ptr,*idx;
    double *val;
} lis_sa_bsr;
typedef struct {
    lis_sa_bsr A,P,R;      /* R is the transpose of P */
    double *dinv;          /* inverse diagonal blocks, br x br each */
    double rho;            /* upper estimate of the spectrum of dinv*A */
    double *b,*x,*r,*z;    /* native cycle work vectors */
} lis_sa_level;
typedef struct {
    int nlevels,degree,modes;
    lis_sa_level level[LIS_MFAMG_SA_MAX_LEVELS];
    int nd;                /* unknowns of the last level */
    double *inv;           /* its explicit inverse, row-major */
    double complexity;
} lis_mfamg_sa;
/* Fourth-kind Chebyshev smoother, z=c1*z+c2*dinv*r, x+=beta*z. The beta
 * weights are those of J. Lottes, Optimal polynomial smoothers for multigrid
 * V-cycles (2023). i counts from 1. */
#define LIS_MFAMG_SA_MAX_DEGREE 4
static inline void lis_sa_chebyshev(int degree,int i,double rho,
    double *c1,double *c2,double *beta)
{
    static const double b[4][4]={
        {1.125,0,0,0},
        {1.02387287570313,1.26408905371085,0,0},
        {1.00842544782028,1.08867839208730,1.33753125909618,0},
        {1.00391310427285,1.04035811188593,1.14863498546254,1.38268869241000}};
    *c1=i==1?0.:(2.*i-3)/(2.*i+1);
    *c2=(8.*i-4)/((2.*i+1)*rho);
    *beta=b[degree-1][i-1];
}
#endif
