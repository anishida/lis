/* Application-owned bounded exact signed Schur reduction for real CSR.
 * No change of the original equations, no global direct factorization. */
#ifndef FEA_SIGNED_REDUCE_H
#define FEA_SIGNED_REDUCE_H
#include <stddef.h>
#include <stdint.h>
typedef struct {int n,nnz,*p,*j;double *a;} fsr_csr;
typedef struct fsr_factor fsr_factor;
/* Return 0 on success (including no safe pivots), nonzero on failure.
 * Caller supplies zero-initialized outputs. S owns its CSR arrays. */
int fsr_build(int n,int nnz,const int *p,const int *j,const double *a,
              fsr_factor **out,fsr_csr *s);
void fsr_free(fsr_factor *f);
void fsr_csr_free(fsr_csr *s);
int fsr_retained(const fsr_factor *f,int i); /* -1 for eliminated */
int fsr_pairs(const fsr_factor *f);
/* Work has n doubles, distinct from b, r, xc and x. No in-place aliasing.
 * Preserve work between reduce and lift for the same right hand side. */
int fsr_reduce(const fsr_factor *f,const double *b,double *work,double *r);
int fsr_lift(const fsr_factor *f,const double *work,const double *xc,double *x);
#endif
