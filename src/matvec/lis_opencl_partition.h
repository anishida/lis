/* Private synchronous adapter from a validated, owned RAS factor snapshot
 * to the existing native triangular/ISAI engine. No solver admission change.
 * Row views borrow the snapshot only until setup returns.
 */
#ifndef LIS_OPENCL_PARTITION_H
#define LIS_OPENCL_PARTITION_H
#include "../precon/lis_ilut_ras_export.h"
#include "lis_matvec_opencl.h"
static inline int lis_opencl_partition_setup(lis_opencl_state *s,
                                              const LIS_ILUT_RAS_EXPORT *p)
{
    int *count[2]={NULL,NULL},**idx[2]={NULL,NULL};
    double **val[2]={NULL,NULL};
    int i,k,n,ok=0;
    if(!s || !p || p->n<=0 || p->n==INT_MAX || p->domains<2 ||
       p->domains>16 || !p->diag || !p->perm || !p->colperm ||
       !p->row_scale || !p->col_scale) return 0;
    n=p->n;
    if((size_t)n>SIZE_MAX/sizeof(int *) ||
       (size_t)n>SIZE_MAX/sizeof(double *) ||
       (size_t)n>SIZE_MAX/sizeof(int)) return 0;
    for(k=0;k<2;k++) {
        if(p->nnz[k]<0 || !p->ptr[k] || !p->index[k] || !p->value[k] ||
           p->ptr[k][0]!=0 || p->ptr[k][n]!=p->nnz[k]) goto done;
        count[k]=malloc((size_t)n*sizeof(int));
        idx[k]=malloc((size_t)n*sizeof(*idx[k]));
        val[k]=malloc((size_t)n*sizeof(*val[k]));
        if(!count[k] || !idx[k] || !val[k]) goto done;
        for(i=0;i<n;i++) {
            int l=p->ptr[k][i],u=p->ptr[k][i+1];
            if(l<0 || l>u || u>p->nnz[k]) goto done;
            count[k][i]=u-l; idx[k][i]=p->index[k]+l;
            val[k][i]=p->value[k]+l;
        }
    }
    ok=lis_opencl_ilu_setup(s,n,count[0],idx[0],val[0],
        count[1],idx[1],val[1],p->diag,p->perm,p->colperm,
        p->row_scale,p->col_scale);
done:
    for(k=0;k<2;k++) {free(count[k]);free(idx[k]);free(val[k]);}
    return ok;
}
#endif
