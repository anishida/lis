/* Experimental real CSR block congruence for symmetric indefinite systems.
 * Application-owned; no LIS ABI or default changes. */
#ifndef FEA_CONTACT_BLOCK_H
#define FEA_CONTACT_BLOCK_H
#include <stddef.h>
#include <stdint.h>

enum { FCB_OK=0, FCB_INVALID=1, FCB_MEMORY=2, FCB_NUMERIC=3 };
enum { FCB_GRAM=0, FCB_ABSOLUTE=1 };
typedef struct {
    int n, cap, groups, clipped;
    int *offset, *perm;
    double *factor, *scale;
} fcb_blocks;
/* Input CSR must be square, strictly sorted, finite, exactly symmetric.
 * Owned output must be zero-initialized. On error it is unchanged. */
int fcb_build(int n, int nnz, const int *ptr, const int *col,
              const double *val, int cap, int mode, fcb_blocks *out);
void fcb_free(fcb_blocks *b);
/* Apply C or C^T. Distinct nonoverlapping x/y required. */
int fcb_apply(const fcb_blocks *b, int transpose, const double *x, double *y);
#endif
