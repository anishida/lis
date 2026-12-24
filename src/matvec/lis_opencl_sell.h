/* Shared real FP32/FP64, 32-bit-index SELL-C-sigma layout. LIS BSD license. */
#ifndef LIS_OPENCL_SELL_H
#define LIS_OPENCL_SELL_H
#include <stdlib.h>
#include <stdint.h>
#include <limits.h>

typedef struct {
    int n,c,nslices,slots,nnz;
    int *offset,*row,*col,*csr_to_sell;
    double *value;
} lis_sell;
typedef struct { int row,len; } lis_sell_row;
static inline void lis_sell_free(lis_sell *m)
{
    free(m->offset); free(m->row); free(m->col); free(m->value);
    free(m->csr_to_sell);
    *m=(lis_sell){0};
}
static inline int lis_sell_compare(const void *pa,const void *pb)
{
    const lis_sell_row *a=pa,*b=pb;
    if(a->len!=b->len) return a->len>b->len?-1:1;
    return (a->row>b->row)-(a->row<b->row);
}
/* out must be zero initialized; failure leaves it empty. Input CSR remains
 * authoritative. Limit padding to 50% of nnz before allocating payload. */
static inline int lis_sell_pack_layout_bounded(lis_sell *out,int n,int nnz,const int *ptr,
    const int *idx,int c,int sigma,uint64_t max_bytes)
{
    lis_sell m={0}; lis_sell_row *rows=NULL;
    int i,j,b,s,maxlen,old; size_t k,slots=0,limit;
    if(!out || out->offset || out->row || out->col || out->value || out->csr_to_sell ||
       n<=0 || nnz<=0 || !ptr || !idx ||
       (c!=16 && c!=32 && c!=64) || sigma<c || sigma%c ||
       ptr[0]!=0 || ptr[n]!=nnz) return 0;
    if((size_t)n>SIZE_MAX/sizeof(*rows) ||
       (size_t)n>SIZE_MAX/sizeof(int) ||
       (size_t)nnz>SIZE_MAX/sizeof(double) ||
       (size_t)nnz>SIZE_MAX/sizeof(int)) return 0;
    for(i=0;i<n;++i) if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz) return 0;
    for(i=0;i<nnz;++i) if(idx[i]<0) return 0;
    m.n=n; m.c=c; m.nnz=nnz; m.nslices=1+(n-1)/c;
    if((size_t)m.nslices+1>SIZE_MAX/sizeof(int)) return 0;
    if((uint64_t)n*(sizeof(*rows)+2*sizeof(int))+
       2*((uint64_t)m.nslices+1)*sizeof(int)+(uint64_t)nnz*sizeof(int)>
       max_bytes) return 0;
    rows=malloc((size_t)n*sizeof(*rows));
    m.row=malloc((size_t)n*sizeof(int));
    m.offset=malloc(((size_t)m.nslices+1)*sizeof(int));
    if(!rows || !m.row || !m.offset) goto fail;
    for(i=0;i<n;++i) rows[i]=(lis_sell_row){i,ptr[i+1]-ptr[i]};
    for(b=0;b<n;b+=j) {
        j=n-b<sigma?n-b:sigma;
        qsort(rows+b,(size_t)j,sizeof(*rows),lis_sell_compare);
    }
    limit=(size_t)nnz+(size_t)nnz/2;
    if(limit>INT_MAX) limit=INT_MAX;
    for(s=0;s<m.nslices;++s) {
        b=s*c; j=n-b<c?n-b:c; maxlen=0;
        for(i=0;i<j;++i) if(rows[b+i].len>maxlen) maxlen=rows[b+i].len;
        m.offset[s]=(int)slots;
        if((size_t)maxlen>(limit-slots)/(size_t)c) goto fail;
        slots+=(size_t)c*(size_t)maxlen;
    }
    if(!slots || slots>SIZE_MAX/sizeof(double) || slots>SIZE_MAX/sizeof(int)) goto fail;
    /* Conservative additional host packing plus device mirror bound. */
    if(2*(uint64_t)slots*(sizeof(int)+sizeof(double))+
       (uint64_t)nnz*sizeof(int)+(uint64_t)n*(sizeof(*rows)+2*sizeof(int))+
       2*((uint64_t)m.nslices+1)*sizeof(int)>max_bytes) goto fail;
    m.offset[m.nslices]=(int)slots; m.slots=(int)slots;
    m.col=malloc(slots*sizeof(int));
    m.csr_to_sell=malloc((size_t)nnz*sizeof(int));
    if(!m.col || !m.csr_to_sell) goto fail;
    for(k=0;k<slots;++k) m.col[k]=-1;
    for(i=0;i<n;++i) {
        old=rows[i].row; m.row[i]=old;
        k=(size_t)m.offset[i/c]+(size_t)(i%c);
        for(j=ptr[old];j<ptr[old+1];++j,k+=(size_t)c) {
            m.col[k]=idx[j]; m.csr_to_sell[j]=(int)k;
        }
    }
    free(rows); *out=m; return 1;
fail:
    free(rows); lis_sell_free(&m); return 0;
}
/* Default bound on the packing and mirror estimate, for both precisions. */
#define LIS_SELL_DEFAULT_BYTES (UINT64_C(128)*1024*1024)
static inline int lis_sell_pack_layout(lis_sell *out,int n,int nnz,const int *ptr,
    const int *idx,int c,int sigma)
{
    return lis_sell_pack_layout_bounded(out,n,nnz,ptr,idx,c,sigma,LIS_SELL_DEFAULT_BYTES);
}
/* Typed values are allocated only after the common layout succeeds. */
static inline int lis_sell_pack_bounded(lis_sell *out,int n,int nnz,const int *ptr,
    const int *idx,const double *val,int c,int sigma,uint64_t max_bytes)
{
    int j;
    if(!val || !lis_sell_pack_layout_bounded(out,n,nnz,ptr,idx,c,sigma,max_bytes))return 0;
    out->value=calloc((size_t)out->slots,sizeof(double));
    if(!out->value){lis_sell_free(out);return 0;}
    for(j=0;j<nnz;++j)out->value[out->csr_to_sell[j]]=val[j];
    return 1;
}
static inline int lis_sell_pack(lis_sell *out,int n,int nnz,const int *ptr,
    const int *idx,const double *val,int c,int sigma)
{
    return lis_sell_pack_bounded(out,n,nnz,ptr,idx,val,c,sigma,LIS_SELL_DEFAULT_BYTES);
}
/* Refresh only after exact CSR row-pointer and column-index equality.
 * The packer owns the immutable, injective map; padding is initialized
 * once and never touched. Values may be zero or nonfinite, just as CSR.
 */
static inline void lis_sell_refresh_values(int nnz,const int *csr_to_sell,
    const double *csr_value,double *sell_value)
{
    int j;
    for(j=0;j<nnz;++j) sell_value[csr_to_sell[j]]=csr_value[j];
}
#endif
