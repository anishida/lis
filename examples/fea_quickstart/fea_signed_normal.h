/* Bounded normal-operator construction for an application-owned signed CSR. */
#ifndef FEA_SIGNED_NORMAL_H
#define FEA_SIGNED_NORMAL_H
#include "fea_signed_reduce.h"
/* H = S^T S + 1e-5 diag(S^T S), exact symmetric sorted CSR.
 * No global dense array. Input not modified. Output must be zeroed. */
int fsn_build(const fsr_csr *s, fsr_csr *h);
#endif
