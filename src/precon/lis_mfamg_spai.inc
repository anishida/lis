/* Shared, private SPAI kernel for the library and application examples.
 * Allocation hooks may be defined by the including translation unit.
 * No external symbols or global mutable state. */
#ifndef LIS_MFAMG_SPAI_PRIVATE_H
#define LIS_MFAMG_SPAI_PRIVATE_H
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#include "lis_csr_validate_real64.h"
#ifndef LIS_SPAI_MALLOC
#define LIS_SPAI_MALLOC malloc
#define LIS_SPAI_CALLOC calloc
#define LIS_SPAI_FREE free
#define LIS_SPAI_LOCAL_ALLOCATORS
#endif

enum { LIS_SPAI_MAX_SUPPORT = 16 };
typedef struct {
    int n, nnz, *p, *j;
    double *a;
} lis_spai_csr;

/* Conservative 64 MiB payload ceiling, including correction workspace. */
static inline int lis_spai_validate(int n, int nnz, const int *p,
    const int *j, const double *a, int cap)
{
    if (n <= 0 || nnz <= 0 || cap < 1 || cap > LIS_SPAI_MAX_SUPPORT ||
        n > INT_MAX/cap) return 0;
    uint64_t bytes = UINT64_C(24)*nnz +
        (UINT64_C(128)+UINT64_C(48)*cap)*n + 256;
    if (bytes > UINT64_C(64)*1024*1024) return 0;
    return lis_csr_validate_real64(n, nnz, p, j, a, INT_MAX, INT_MAX,
                                   LIS_CSR_GENERAL, 0);
}

static inline void lis_spai_free(lis_spai_csr *m)
{
    LIS_SPAI_FREE(m->p);
    LIS_SPAI_FREE(m->j);
    LIS_SPAI_FREE(m->a);
    memset(m, 0, sizeof *m);
}

/* CSR transpose, requires valid strictly sorted finite rows. */
static inline int lis_spai_transpose(const lis_spai_csr *m, lis_spai_csr *t)
{
    if (!m || !t || m == t || t->p || t->j || t->a ||
        !lis_csr_validate_real64(m->n, m->nnz, m->p, m->j, m->a,
                                 INT_MAX, INT_MAX, LIS_CSR_GENERAL, 0)) return 1;
    int n = m->n, k = m->nnz;
    t->n = n;
    t->nnz = k;
    t->p = LIS_SPAI_CALLOC((size_t)n+1, sizeof(int));
    t->j = LIS_SPAI_MALLOC((size_t)k*sizeof(int));
    t->a = LIS_SPAI_MALLOC((size_t)k*sizeof(double));
    int *next = LIS_SPAI_MALLOC((size_t)n*sizeof(int));
    if (!t->p || !t->j || !t->a || !next) {
        LIS_SPAI_FREE(next);
        lis_spai_free(t);
        return 1;
    }
    for (int i = 0; i < n; ++i)
        for (int z = m->p[i]; z < m->p[i+1]; ++z)
            t->p[m->j[z]+1]++;
    for (int i = 0; i < n; ++i) {
        t->p[i+1] += t->p[i];
        next[i] = t->p[i];
    }
    for (int i = 0; i < n; ++i) {
        for (int z = m->p[i]; z < m->p[i+1]; ++z) {
            int p = next[m->j[z]]++;
            t->j[p] = i;
            t->a[p] = m->a[z];
        }
    }
    LIS_SPAI_FREE(next);
    return 0;
}

static inline double lis_spai_column_dot(const lis_spai_csr *t,
                                        const double *norm, int i, int j)
{
    int a = t->p[i], b = t->p[j], ae = t->p[i+1], be = t->p[j+1];
    double s = 0;
    while (a < ae && b < be) {
        int x = t->j[a], y = t->j[b];
        if (x == y) {
            s += (t->a[a]/norm[i])*(t->a[b]/norm[j]);
            ++a;
            ++b;
        } else if (x < y) ++a;
        else ++b;
    }
    return s;
}

/* Cholesky of normalized local Gram + ridge; explicit unregularized defect. */
static inline int lis_spai_fit(int k,
    double G[LIS_SPAI_MAX_SUPPORT][LIS_SPAI_MAX_SUPPORT],
    const double *h, double *c, double *def)
{
    double L[LIS_SPAI_MAX_SUPPORT][LIS_SPAI_MAX_SUPPORT] = {{0}};
    double z[LIS_SPAI_MAX_SUPPORT];
    for (int i = 0; i < k; ++i) {
        for (int j = 0; j <= i; ++j) {
            double q = G[i][j];
            for (int l = 0; l < j; ++l) q -= L[i][l]*L[j][l];
            if (i == j) {
                q += 1e-10;
                if (!(q > 0) || !isfinite(q)) return 1;
                L[i][j] = sqrt(q);
            } else L[i][j] = q/L[j][j];
        }
        double q = h[i];
        for (int j = 0; j < i; ++j) q -= L[i][j]*z[j];
        z[i] = q/L[i][i];
    }
    double cn = 0;
    for (int i = k-1; i >= 0; --i) {
        double q = z[i];
        for (int j = i+1; j < k; ++j) q -= L[j][i]*c[j];
        c[i] = q/L[i][i];
        cn += c[i]*c[i];
    }
    if (!isfinite(cn) || cn > 1e8) return 1;
    long double err = 1;
    for (int i = 0; i < k; ++i) {
        err -= 2*(long double)c[i]*h[i];
        for (int j = 0; j < k; ++j) err += (long double)c[i]*G[i][j]*c[j];
    }
    if (!isfinite((double)err) || err < -1e-6 || err > 1+1e-9) return 1;
    *def = fmax(0,(double)err);
    return 0;
}

/* Fit columns of M to S M ~= I. Candidate support: strongest normalized
 * coefficients in row i, plus i. Prefix 1,4,8,k; unchanged fit/gates. */
static inline int lis_spai_build(const lis_spai_csr *s, int cap, int adaptive,
    lis_spai_csr *m, double *mean, double *worst, int *used)
{
    if (!s || !m || !mean || !worst || !used || m->p || m->j || m->a ||
        !lis_spai_validate(s->n,s->nnz,s->p,s->j,s->a,cap)) return 1;
    int n = s->n;
    lis_spai_csr t = {0}, cols = {0};
    double *norm = LIS_SPAI_CALLOC(n,sizeof(double));
    int *count = LIS_SPAI_CALLOC(n,sizeof(int));
    int *idx = LIS_SPAI_MALLOC((size_t)n*cap*sizeof(int));
    double *val = LIS_SPAI_MALLOC((size_t)n*cap*sizeof(double));
    int rc = 1;
    if (!norm || !count || !idx || !val || lis_spai_transpose(s,&t)) goto done;
    for (int j = 0; j < n; ++j) {
        double v = 0;
        for (int z = t.p[j]; z < t.p[j+1]; ++z) v = hypot(v,t.a[z]);
        norm[j] = v;
    }
    double sum = 0, mx = 0;
    int nz = 0, empty = 0;
    for (int i = 0; i < n; ++i) {
        int js[LIS_SPAI_MAX_SUPPORT], k = 0, bk = 0;
        double score[LIS_SPAI_MAX_SUPPORT], h[LIS_SPAI_MAX_SUPPORT];
        double G[LIS_SPAI_MAX_SUPPORT][LIS_SPAI_MAX_SUPPORT];
        double c[LIS_SPAI_MAX_SUPPORT], best[LIS_SPAI_MAX_SUPPORT] = {0}, bd = 1;
        if (norm[i] > 1e-150 && isfinite(norm[i])) {
            js[k] = i;
            score[k++] = INFINITY;
        }
        for (int z = s->p[i]; z < s->p[i+1]; ++z) {
            int j = s->j[z];
            if (j == i || !(norm[j] > 1e-150) || !isfinite(norm[j])) continue;
            double a = fabs(s->a[z])/norm[j];
            if (a <= 0) continue;
            int q = k;
            while (q > 0 && (a > score[q-1] || (a == score[q-1] && j < js[q-1]))) --q;
            if (q >= cap) continue;
            int end = k < cap ? k : cap-1;
            for (int l = end; l > q; --l) {
                js[l] = js[l-1];
                score[l] = score[l-1];
            }
            js[q] = j;
            score[q] = a;
            if (k < cap) ++k;
        }
        for (int a = 0; a < k; ++a) {
            int j = js[a];
            h[a] = 0;
            for (int z = s->p[i]; z < s->p[i+1]; ++z) {
                if (s->j[z] == j) {
                    h[a] = s->a[z]/norm[j];
                    break;
                }
            }
            for (int b = 0; b <= a; ++b)
                G[a][b] = G[b][a] = lis_spai_column_dot(&t,norm,j,js[b]);
        }
        for (int a = 1; a <= k; ++a) {
            if (a != 1 && a != 4 && a != 8 && a != k) continue;
            double err;
            if (lis_spai_fit(a,G,h,c,&err)) continue;
            if (err < bd-1e-14) {
                if (adaptive && bk >= 4 && bd-err < .01) break;
                bd = err;
                bk = a;
                memcpy(best,c,(size_t)a*sizeof(double));
            }
            if (adaptive && bd < .01) break;
        }
        for (int a = 0; a < bk; ++a) {
            idx[(size_t)i*cap+a] = js[a];
            val[(size_t)i*cap+a] = best[a]/norm[js[a]];
        }
        count[i] = bk;
        nz += bk;
        empty += bk == 0;
        sum += bd;
        mx = fmax(mx,bd);
    }
    cols.n = n;
    cols.nnz = nz;
    cols.p = LIS_SPAI_MALLOC(((size_t)n+1)*sizeof(int));
    cols.j = LIS_SPAI_MALLOC((size_t)nz*sizeof(int));
    cols.a = LIS_SPAI_MALLOC((size_t)nz*sizeof(double));
    if (!cols.p || !cols.j || !cols.a || !nz) goto done;
    int z = 0;
    for (int i = 0; i < n; ++i) {
        cols.p[i] = z;
        int k = count[i], *j = idx+(size_t)i*cap;
        double *a = val+(size_t)i*cap;
        for (int l = 1; l < k; ++l) {
            int jj = j[l], p = l;
            double aa = a[l];
            while (p && j[p-1] > jj) {
                j[p] = j[p-1];
                a[p] = a[p-1];
                --p;
            }
            j[p] = jj;
            a[p] = aa;
        }
        for (int l = 0; l < k; ++l) {
            cols.j[z] = j[l];
            cols.a[z++] = a[l];
        }
    }
    cols.p[n] = z;
    if (lis_spai_transpose(&cols,m)) goto done;
    *mean = sum/n;
    *worst = mx;
    *used = n-empty;
    rc = 0;
done:
    lis_spai_free(&t);
    lis_spai_free(&cols);
    LIS_SPAI_FREE(norm);
    LIS_SPAI_FREE(count);
    LIS_SPAI_FREE(idx);
    LIS_SPAI_FREE(val);
    return rc;
}

static inline void lis_spai_apply(const lis_spai_csr *m, const double *r, double *d)
{
    for (int i = 0; i < m->n; ++i) {
        double q = 0;
        for (int z = m->p[i]; z < m->p[i+1]; ++z) q += m->a[z]*r[m->j[z]];
        d[i] = q;
    }
}

/* Admission and correction retain the original arithmetic and quality gates. */
static inline int lis_spai_terminal_setup(const lis_spai_csr *a, lis_spai_csr *m,
                                          double **work, double *mean)
{
    double worst = 1;
    int used = 0;
    *mean = 1;
    *work = NULL;
    if (lis_spai_build(a,8,0,m,mean,&worst,&used)) return 0;
    if (isfinite(*mean) && *mean >= 0 && *mean <= .25)
        *work = LIS_SPAI_MALLOC((size_t)5*a->n*sizeof(double));
    if (!*work) {
        lis_spai_free(m);
        return 0;
    }
    return 1;
}

/* Transactional MR correction to an existing terminal approximation x.
 * Only commit if recomputed residual is smaller. Scratch is 5*n doubles. */
static inline int lis_spai_terminal_correct(const lis_spai_csr *a,
    const lis_spai_csr *m, const double *b, double *x, double *work)
{
    int n = a->n;
    double *r = work, *d = r+n, *h = d+n, *trial = h+n, *ax = trial+n;
    long double old = 0, num = 0, den = 0, after = 0;
    lis_spai_apply(a,x,ax);
    for (int i = 0; i < n; ++i) {
        r[i] = b[i]-ax[i];
        if (!isfinite(r[i])) return 0;
        old += (long double)r[i]*r[i];
    }
    if (!(old > 0) || !isfinite(old)) return 0;
    lis_spai_apply(m,r,d);
    lis_spai_apply(a,d,h);
    for (int i = 0; i < n; ++i) {
        if (!isfinite(d[i]) || !isfinite(h[i])) return 0;
        num += (long double)r[i]*h[i];
        den += (long double)h[i]*h[i];
    }
    if (!(den > 0) || !isfinite(num) || !isfinite(den)) return 0;
    double alpha = (double)(num/den);
    if (!isfinite(alpha)) return 0;
    for (int i = 0; i < n; ++i) {
        trial[i] = x[i]+alpha*d[i];
        if (!isfinite(trial[i])) return 0;
    }
    lis_spai_apply(a,trial,ax);
    for (int i = 0; i < n; ++i) {
        double v = b[i]-ax[i];
        if (!isfinite(v)) return 0;
        after += (long double)v*v;
    }
    if (!isfinite(after) || !(after < old*(1-1e-4L))) return 0;
    memcpy(x,trial,(size_t)n*sizeof(double));
    return 1;
}

/* Independent flexible direction, not a correction added to CA.
 * Candidate is alpha*M*r, with alpha minimizing ||r-S*alpha*M*r||.
 * Return 1 on acceptance. Caller owns scratch d,h, each n entries.
 * One S SpMV per trial; the outer Arnoldi solver computes its own image. */
static inline int lis_spai_flexible_direction(const lis_spai_csr *s,const lis_spai_csr *m,
                               const double *r,double *d,double *h,
                               unsigned long *products,double *ratio)
{
    long double old=0,num=0,den=0,after=0;
    int n=s->n;
    for(int i=0;i<n;i++){
        if(!isfinite(r[i]))return 0;
        old+=(long double)r[i]*r[i];
    }
    if(!(old>0)||!isfinite(old))return 0;
    lis_spai_apply(m,r,d);
    for(int i=0;i<n;i++)if(!isfinite(d[i]))return 0;
    (*products)++;lis_spai_apply(s,d,h);
    for(int i=0;i<n;i++){
        if(!isfinite(d[i])||!isfinite(h[i]))return 0;
        num+=(long double)r[i]*h[i];den+=(long double)h[i]*h[i];
    }
    if(!(den>0)||!isfinite(num)||!isfinite(den))return 0;
    double alpha=(double)(num/den);
    if(!isfinite(alpha)||alpha==0)return 0;
    for(int i=0;i<n;i++){
        long double e=(long double)r[i]-(long double)alpha*h[i];
        after+=e*e;
        d[i]*=alpha;
        if(!isfinite(d[i]))return 0;
    }
    /* Reject negligible alignment. Predicted residual only: actual
     * outer Arnoldi image is recomputed by LIS from the returned d. */
    if(!isfinite(after)||!(after<old*(1-1e-4L)))return 0;
    if(ratio)*ratio=(double)sqrtl(after/old);
    return 1;
}

#ifdef LIS_SPAI_LOCAL_ALLOCATORS
#undef LIS_SPAI_MALLOC
#undef LIS_SPAI_CALLOC
#undef LIS_SPAI_FREE
#undef LIS_SPAI_LOCAL_ALLOCATORS
#endif
#endif
