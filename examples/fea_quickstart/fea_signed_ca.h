/* Application-linked USERDEF for the signed retained CSR. */
#ifndef FEA_SIGNED_CA_H
#define FEA_SIGNED_CA_H
#include "lis.h"
/* Register once per process; requires explicit interpolation modes and
 * contact partition for every retained row. Real FP64 int32 serial rank. */
LIS_INT fsca_register(void);
/* Diagnostics for a live USERDEF context. */
LIS_INT fsca_info(LIS_PRECON pc,int *normal_nnz,unsigned long *cycles,unsigned long *applications);
#endif
