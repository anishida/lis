/* Internal real FP64/int32 CSR validation; no public LIS API. */
#ifndef LIS_CSR_VALIDATE_REAL64_H
#define LIS_CSR_VALIDATE_REAL64_H
#include <math.h>
#include <limits.h>

enum { LIS_CSR_MAX_ROWS = 250000, LIS_CSR_MAX_NNZ = 6000000 };
enum lis_csr_symmetry {
    LIS_CSR_GENERAL,
    LIS_CSR_SYMMETRIC_STORAGE,
    LIS_CSR_SYMMETRIC_VALUES
};

static inline int lis_csr_find_column(const int *ptr, const int *col,
                                      int row, int target)
{
    int lo = ptr[row], hi = ptr[row+1];
    while (lo < hi) {
        int mid = lo + (hi-lo)/2;
        if (col[mid] < target) lo = mid+1;
        else hi = mid;
    }
    return lo < ptr[row+1] && col[lo] == target ? lo : -1;
}

/* The caller owns arrays of the stated lengths. Validate all row offsets
 * and indices before indexing a transposed row. No allocation or mutation. */
static inline int lis_csr_validate_real64(int n, int nnz, const int *ptr,
    const int *col, const double *val, int max_rows, int max_nnz,
    enum lis_csr_symmetry symmetry, int nonempty_rows)
{
    if (n < 1 || n > max_rows || nnz < 1 || nnz > max_nnz ||
        !ptr || !col || !val || ptr[0] != 0 || ptr[n] != nnz)
        return 0;
    for (int i = 0; i < n; ++i) {
        if (ptr[i] < 0 || ptr[i+1] < ptr[i] || ptr[i+1] > nnz ||
            (nonempty_rows && ptr[i+1] == ptr[i])) return 0;
        int last = -1;
        for (int k = ptr[i]; k < ptr[i+1]; ++k) {
            if (col[k] <= last || col[k] >= n || !isfinite(val[k])) return 0;
            last = col[k];
        }
    }
    if (symmetry == LIS_CSR_GENERAL) return 1;
    for (int i = 0; i < n; ++i) {
        for (int k = ptr[i]; k < ptr[i+1]; ++k) {
            int j = lis_csr_find_column(ptr, col, col[k], i);
            if (j < 0) {
                if (symmetry == LIS_CSR_SYMMETRIC_STORAGE || val[k] != 0)
                    return 0;
            } else if (val[j] != val[k]) return 0;
        }
    }
    return 1;
}
#endif
