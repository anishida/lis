#ifndef FEA_MINRES_CONTINUE_H
#define FEA_MINRES_CONTINUE_H
#include <stddef.h>
#include <stdint.h>
/* Standalone FP64 real symmetric CSR recurrence. Borrow immutable A,b for the
 * lifetime of the state. cap=0 identity, otherwise fcb_build Gram/AV.
 * This is application-owned, not the native LIS solver or its status. */
typedef struct fmc_state fmc_state;
enum { FMC_OK=0, FMC_INVALID=1, FMC_MEMORY=2, FMC_NUMERIC=3 };
int fmc_create(int n,int nnz,const int *p,const int *j,const double *a,
               const double *b,const double *x0,int cap,int mode,fmc_state **out);
void fmc_free(fmc_state *s);
/* Advance without a Lanczos restart. Successful steps remain committed if a
 * subsequent step fails; a failed step does not modify the recurrence. */
int fmc_advance(fmc_state *s,uint64_t steps);
/* Physical x=x0+C*y, original relative residual, and total iterations.
 * All outputs are committed only after finite independent certification. */
int fmc_result(fmc_state *s,double *x,double *relative,uint64_t *iterations);
/* Local same-build checkpoint; caller owns byte buffer and durable file I/O.
 * Not a portable interchange format or security authentication. */
size_t fmc_checkpoint_size(const fmc_state *s);
int fmc_save(const fmc_state *s,void *buf,size_t bytes);
/* Restore into a freshly initialized or live state with the same A,b,C.
 * A corrupt/mismatched checkpoint does not change the live state. */
int fmc_restore(fmc_state *s,const void *buf,size_t bytes);
#endif
