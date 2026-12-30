/* Smoothed-aggregation hierarchy shared by the native cycle and its private
 * device copy. Real FP64, 32-bit indices, no LIS types. LIS BSD license. */
#ifndef LIS_MFAMG_SA_H
#define LIS_MFAMG_SA_H
#define LIS_MFAMG_SA_MAX_LEVELS 16
/* Loop over the vectors of a block. Without the request compilers unroll the short
 * loop first and then vectorize it badly. */
#if defined(_OPENMP) && _OPENMP>=201307
#define LIS_EACH(e,n) _Pragma("omp simd") for(e=0;e<(n);++e)
#else
#define LIS_EACH(e,n) for(e=0;e<(n);++e)
#endif
/* nr x nc blocks of br x bc entries, block CSR, row-major blocks. */
typedef struct {
    int nr,nc,br,bc;
    int *ptr,*idx;
    double *val;
} lis_sa_bsr;
/* Nodes joined by stiff springs, such as penalty contact, and the block
 * factorization L D L^T of their submatrix. Lists use the elimination order. */
typedef struct {
    int n,bs;
    int *node;             /* level node of every zone node */
    int *at;               /* level node -> zone node, -1 outside */
    int *ptr,*idx;         /* columns of L below the diagonal */
    double *val,*dinv,*w;  /* blocks of L, inverse blocks of D, work vector */
    double stiff;          /* largest coupling over the softest stiffness of its node */
} lis_sa_zone;
/* Small groups of tightly coupled nodes, such as those through a thin wall,
 * and the explicit inverses of their submatrices. */
typedef struct {
    int n;                 /* groups of at least two nodes */
    int *ptr,*node;        /* level nodes of every group */
    int *in;               /* 1 for the nodes in a group */
    size_t *at;            /* start of the inverse of every group */
    double *inv;
    double rho;            /* as in lis_sa_level, with the groups */
} lis_sa_patch;
typedef struct {
    lis_sa_bsr A,P,R;      /* R is the transpose of P */
    lis_sa_bsr T;          /* unsmoothed P: one block per aggregated node */
    double *dinv;          /* inverse diagonal blocks, br x br each */
    double rho;            /* upper estimate of the spectrum of dinv*A */
    double *top[2];        /* its leading vector, without and with the groups */
    double last[2];        /* the estimates of the last full runs, 0: none */
    double *b,*x,*r,*z;    /* native cycle work vectors */
    int *ap_ptr,*ap_idx;   /* pattern of A*P */
    double theta;          /* strength threshold of the aggregates */
    int stranded;          /* nodes without a strong coupling in their aggregate */
    lis_sa_zone *zone;     /* level 0 only; NULL without stiff springs */
    lis_sa_patch *patch;   /* NULL without tightly coupled nodes */
    int *group;            /* group of every node at the setup, or NULL */
    char *dead;            /* unknowns of modes that vanished; NULL on level 0 */
} lis_sa_level;
/* Values and work vectors of one level as the cycle uses them. */
typedef struct { double *A,*P,*R,*dinv,*group,*b,*x,*r,*z; } lis_sa_values_d;
typedef struct { float *A,*P,*R,*dinv,*group,*b,*x,*r,*z; } lis_sa_values_s;
typedef struct {
    int nlevels,degree,modes;
    lis_sa_level level[LIS_MFAMG_SA_MAX_LEVELS];
    int nd;                /* unknowns of the last level */
    double *inv;           /* its explicit inverse, row-major */
    lis_sa_values_s *single; /* binary32 copy for the native cycle, or NULL */
    float *inv_s;          /* inv in binary32, with single */
    int rounding;          /* the method tolerates binary32 with a contact zone */
    int want_single;       /* make the copy when the native cycle first runs */
    int sequence;          /* belongs to lis_solve_sequence(): worth keeping on a device */
    double complexity;
    int n;                 /* unknowns of the system */
    int *pos;              /* system unknown -> level 0 unknown; NULL: identity */
    unsigned long long key;/* fingerprint of the setup input besides the matrix */
    int first_iter;        /* iterations of the first solve, 0: not yet known */
    int refreshes;         /* numeric refreshes since the setup */
    unsigned long long device_id; /* set by the first device copy, 0: none yet */
    int local_rows;        /* fine block rows changed by a local refresh, -1 otherwise */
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

/* Early stop for a hopeless iteration. The best residual so far gives a mean
 * convergence rate; the solve is given up when the iteration count projected
 * from it stays above limit for LIS_SLOW_PATIENCE iterations in a row. */
#include <math.h>
#define LIS_SLOW_WARMUP 20
#define LIS_SLOW_PATIENCE 10
typedef struct { double first,best; int count; } lis_slow_guard;
static inline int lis_slow_check(lis_slow_guard *g,int iter,double residual,double tol,int limit)
{
    double projected;
    if(limit<=0 || !(tol>0)) return 0;
    if(iter==1) { g->first=g->best=residual;g->count=0;return 0; }
    if(residual<g->best) g->best=residual;
    if(iter<LIS_SLOW_WARMUP) return 0;
    projected=g->best<g->first?1+(iter-1)*log(g->first/tol)/log(g->first/g->best):HUGE_VAL;
    g->count=projected>limit?g->count+1:0;
    return g->count>=LIS_SLOW_PATIENCE;
}
#endif
