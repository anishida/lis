/* Native OOM regression for the real BSR/BSC/VBR allocators. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "lis_matrix_materialize.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#ifndef LIS_TEST_OOM
#error "testoomalloc requires --enable-oom-tests"
#endif

#define CHECK(expr) do { \
    if( !(expr) ) { \
        fprintf(stderr,"testoomalloc:%d: %s failed\n",__LINE__,#expr); \
        return 1; \
    } \
} while(0)

extern LIS_INT lis_matrix_malloc_bsr(LIS_INT,LIS_INT,LIS_INT,LIS_INT,
                                     LIS_INT **,LIS_INT **,LIS_SCALAR **);
extern LIS_INT lis_matrix_malloc_bsc(LIS_INT,LIS_INT,LIS_INT,LIS_INT,
                                     LIS_INT **,LIS_INT **,LIS_SCALAR **);
extern LIS_INT lis_matrix_malloc_vbr(LIS_INT,LIS_INT,LIS_INT,LIS_INT,LIS_INT,
                                     LIS_INT **,LIS_INT **,LIS_INT **,
                                     LIS_INT **,LIS_INT **,LIS_SCALAR **);

typedef LIS_INT (*block_fn)(LIS_INT,LIS_INT,LIS_INT,LIS_INT,
                            LIS_INT **,LIS_INT **,LIS_SCALAR **);

static int check_block(const char *name, block_fn alloc, size_t base)
{
    size_t i,bytes,used;
    LIS_INT *ptr,*index,rc;
    LIS_SCALAR *value;

    CHECK(!lis_memory_get_payload_stats(&bytes,NULL,NULL,NULL));
    for(i=1;i<=3;i++) {
        ptr=(LIS_INT *)(uintptr_t)1;
        index=(LIS_INT *)(uintptr_t)1;
        value=(LIS_SCALAR *)(uintptr_t)1;
        lis_test_oom_begin(i);
        rc=alloc(12,2,3,5,&ptr,&index,&value);
        lis_test_oom_end();
        CHECK(rc==LIS_OUT_OF_MEMORY);
        CHECK(ptr==NULL && index==NULL && value==NULL);
        CHECK(lis_test_oom_calls()==i);
        CHECK(lis_test_oom_live()==base);
        CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==bytes);
    }
    lis_test_oom_begin(0); /* Count all successful allocations. */
    rc=alloc(12,2,3,5,&ptr,&index,&value);
    lis_test_oom_end();
    CHECK(rc==LIS_SUCCESS && ptr && index && value);
    CHECK(lis_test_oom_calls()==3);
    CHECK(lis_test_oom_live()==base+3);
    ptr[0]=1; index[0]=2; value[0]=(LIS_SCALAR)3.5;
    CHECK(ptr[0]==1 && index[0]==2);
    lis_free2(3,ptr,index,value);
    CHECK(lis_test_oom_live()==base);
    CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==bytes);
    printf("%s: three failure paths and success passed\n",name);
    return 0;
}

static int check_vbr(size_t base)
{
    size_t i,bytes,used;
    LIS_INT *row,*col,*ptr,*bptr,*index,rc;
    LIS_SCALAR *value;

    CHECK(!lis_memory_get_payload_stats(&bytes,NULL,NULL,NULL));
    for(i=1;i<=6;i++) {
        row=(LIS_INT *)(uintptr_t)1;
        col=(LIS_INT *)(uintptr_t)1;
        ptr=(LIS_INT *)(uintptr_t)1;
        bptr=(LIS_INT *)(uintptr_t)1;
        index=(LIS_INT *)(uintptr_t)1;
        value=(LIS_SCALAR *)(uintptr_t)1;
        lis_test_oom_begin(i);
        rc=lis_matrix_malloc_vbr(12,48,6,4,5,
                                &row,&col,&ptr,&bptr,&index,&value);
        lis_test_oom_end();
        CHECK(rc==LIS_OUT_OF_MEMORY);
        CHECK(row==NULL && col==NULL && ptr==NULL);
        CHECK(bptr==NULL && index==NULL && value==NULL);
        CHECK(lis_test_oom_calls()==i);
        CHECK(lis_test_oom_live()==base);
        CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==bytes);
    }
    lis_test_oom_begin(0);
    rc=lis_matrix_malloc_vbr(12,48,6,4,5,
                            &row,&col,&ptr,&bptr,&index,&value);
    lis_test_oom_end();
    CHECK(rc==LIS_SUCCESS);
    CHECK(row && col && ptr && bptr && index && value);
    CHECK(lis_test_oom_calls()==6);
    CHECK(lis_test_oom_live()==base+6);
    row[0]=1; col[0]=2; ptr[0]=3; bptr[0]=4; index[0]=5;
    value[0]=(LIS_SCALAR)6;
    CHECK(row[0]==1 && col[0]==2 && ptr[0]==3 && bptr[0]==4 && index[0]==5);
    lis_free2(6,row,col,ptr,bptr,index,value);
    CHECK(lis_test_oom_live()==base);
    CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==bytes);
    puts("VBR: six failure paths and success passed");
    return 0;
}


/* The non-split transposed BSR SpMV used to dereference a failed
 * OpenMP scratch allocation. Check identical output after injected OOM. */
static int check_bsr_transpose_oom(size_t base)
{
#ifdef _OPENMP
    struct LIS_MATRIX_STRUCT a;
    LIS_INT ptr[3]={0,2,3};
    LIS_INT cols[3]={0,1,1};
    LIS_SCALAR values[3]={(LIS_SCALAR)2.0,(LIS_SCALAR)3.0,
                          (LIS_SCALAR)4.0};
    LIS_SCALAR x[2]={(LIS_SCALAR)5.0,(LIS_SCALAR)7.0};
    LIS_SCALAR y[2]={0,0};
    memset(&a,0,sizeof(a));
    a.n=2; a.np=2; a.nr=2; a.nc=2;
    a.bnr=1; a.bnc=1;
    a.is_splited=LIS_FALSE;
    a.bptr=ptr; a.bindex=cols; a.value=values;

    lis_test_oom_begin(0);
    lis_matvech_bsr(&a,x,y);
    lis_test_oom_end();
    CHECK(lis_test_oom_calls()==1);
    CHECK(lis_test_oom_live()==base);
    CHECK(y[0]==(LIS_SCALAR)10.0 && y[1]==(LIS_SCALAR)43.0);

    y[0]=y[1]=(LIS_SCALAR)-99.0;
    lis_test_oom_begin(1);
    lis_matvech_bsr(&a,x,y);
    lis_test_oom_end();
    CHECK(lis_test_oom_calls()==1);
    CHECK(lis_test_oom_live()==base);
    CHECK(y[0]==(LIS_SCALAR)10.0 && y[1]==(LIS_SCALAR)43.0);

    /* Transpose scatter can write an off-process column: np > n.
     * Both OpenMP reduction and serial OOM fallback must initialize
     * the complete y[0..np-1] range, including the third entry. */
    {
        LIS_SCALAR y_halo[3]={(LIS_SCALAR)-99.0,(LIS_SCALAR)-99.0,
                              (LIS_SCALAR)-99.0};
        a.np=3; a.nc=3;
        cols[1]=2; /* Row 0: 2*x[0] into y[0], 3*x[0] into y[2]. */
        lis_test_oom_begin(0);
        lis_matvech_bsr(&a,x,y_halo);
        lis_test_oom_end();
        CHECK(lis_test_oom_calls()==1);
        CHECK(lis_test_oom_live()==base);
        CHECK(y_halo[0]==(LIS_SCALAR)10.0 &&
              y_halo[1]==(LIS_SCALAR)28.0 &&
              y_halo[2]==(LIS_SCALAR)15.0);

        y_halo[0]=y_halo[1]=y_halo[2]=(LIS_SCALAR)-99.0;
        lis_test_oom_begin(1);
        lis_matvech_bsr(&a,x,y_halo);
        lis_test_oom_end();
        CHECK(lis_test_oom_calls()==1);
        CHECK(lis_test_oom_live()==base);
        CHECK(y_halo[0]==(LIS_SCALAR)10.0 &&
              y_halo[1]==(LIS_SCALAR)28.0 &&
              y_halo[2]==(LIS_SCALAR)15.0);
    }
    puts("BSR transpose: OpenMP scratch and injected OOM fallback passed");
#else
    (void)base;
    puts("BSR transpose OOM: skipped (requires OpenMP)");
#endif
    return 0;
}

static int check_payload_fault_injection(void)
{
    size_t base,used;
    void *p;
    CHECK(!lis_memory_get_payload_stats(&base,NULL,NULL,NULL));
    lis_test_oom_begin(1);
    p=lis_malloc(32,"budget OOM injection");
    lis_test_oom_end();
    CHECK(p==NULL);
    CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==base);
    p=lis_malloc(32,"budget OOM realloc");
    CHECK(p!=NULL);
    lis_test_oom_begin(1);
    CHECK(lis_realloc(p,64)==NULL);
    lis_test_oom_end();
    CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==base+32);
    lis_free(p);
    CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==base);
    puts("PAYLOAD_BUDGET_FAULT_INJECTION PASS");
    return 0;
}

/* Exercise both the assembly and direct destruction of row work storage.
 * All tracker entries, including bulk frees, must balance payload bytes. */
static int check_payload_matrix_lifecycle(void)
{
    size_t base,used,live;
    LIS_MATRIX A=NULL;
    LIS_INT i,assembled;
    live=lis_test_oom_live();
    CHECK(!lis_memory_get_payload_stats(&base,NULL,NULL,NULL));
    for(assembled=0;assembled<2;assembled++)
    {
        CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
        CHECK(!lis_matrix_set_size(A,0,4));
        for(i=0;i<A->n;i++)
        {
            CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i+A->is,i+A->is,
                                        (LIS_SCALAR)2,A));
        }
        if(assembled)
        {
            CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR));
            CHECK(!lis_matrix_assemble(A));
        }
        CHECK(!lis_matrix_destroy(A));
        A=NULL;
        CHECK(lis_test_oom_live()==live);
        CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==base);
    }
    puts("PAYLOAD_MATRIX_LIFECYCLE PASS");
    return 0;
}

static int check_managed_embedding_oom(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    const int32_t p[4]={0,0,0,0},p2[3]={0,0,0};
    const int32_t q2[3]={0,1,1},j2[1]={1};
    const double offdiag[1]={-1},rhs2[2]={0,5};
    const int32_t rp[4]={0,1,2,3},idx[3]={0,1,2};
    const double diag[3]={2,3,4};
    const double rhs[3]={2,6,12};
    LIS_SPARSE_REAL64_DESC desc={0};
    size_t base=lis_test_oom_live(),bytes,used,k,calls;
    LIS_INT err,certified;
    LIS_MATRIX A=NULL,old=NULL,now=NULL;
    LIS_SPLIT_AUTO_SESSION split=NULL;
    LIS_SPARSE_REAL64_VIEW view=NULL;
    LIS_SPARSE_AUTO_SESSION sparse=NULL;
    LIS_AUTO_CERTIFIED_REPORT report;
    double x[3];
    if(sizeof(LIS_SCALAR)!=sizeof(double))
        return 0;
    CHECK(!lis_memory_get_payload_stats(&bytes,NULL,NULL,NULL));
    desc.struct_size=sizeof(desc);
    desc.version=LIS_SPARSE_REAL64_DESC_VERSION;
    desc.format=LIS_SPARSE_REAL64_CSR;
    desc.index_bytes=4;
    desc.n=desc.nnz=3;
    desc.ptr=rp;
    desc.index=idx;
    desc.values=diag;
    /* All allocation ordinals, through the first non-injected success. */
    for(k=1;k<=256;k++)
    {
        lis_test_oom_begin(k);
        err=lis_sparse_real64_view_create(&desc,&view,&A);
        calls=lis_test_oom_calls();
        lis_test_oom_end();
        if(err)
        {
            CHECK(view==NULL && A==NULL);
        }
        else
        {
            CHECK(view && A);
            lis_sparse_real64_view_destroy(view);
        }
        view=NULL;A=NULL;
        CHECK(lis_test_oom_live()==base);
        CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==bytes);
        if(calls<k){CHECK(!err);break;}
    }
    CHECK(k<=256);

    /* Rebind from a functioning two-row session to a three-row one.
     * Each failed bind must preserve the previous matrix identity and
     * usable old numerical coefficients. The numerical solve itself is
     * intentionally outside injection here. */
    for(k=1;k<=256;k++)
    {
        CHECK(!lis_split_auto_session_create(&split));
        CHECK(!lis_split_auto_session_configure_class(split,LIS_AUTO_CLASS_SPD,1e-12,30,3));
        CHECK(!lis_split_auto_session_bind_i32(split,2,0,p2,NULL,0,diag,NULL,NULL));
        CHECK(!lis_split_auto_session_get_matrix(split,&old));
        lis_test_oom_begin(k);
        err=lis_split_auto_session_bind_i32(split,3,0,p,NULL,0,diag,NULL,NULL);
        calls=lis_test_oom_calls();
        lis_test_oom_end();
        if(err)
        {
            CHECK(!lis_split_auto_session_get_matrix(split,&now) && now==old);
            CHECK(!lis_split_auto_session_solve(split,rhs,x,2));
            CHECK(fabs(x[0]-1)<1e-8 && fabs(x[1]-2)<1e-8);
        }
        else
        {
            CHECK(!lis_split_auto_session_solve(split,rhs,x,3));
            CHECK(fabs(x[2]-3)<1e-8);
        }
        lis_split_auto_session_destroy(split);split=NULL;
        CHECK(lis_test_oom_live()==base);
        CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==bytes);
        if(calls<k){CHECK(!err);break;}
    }
    CHECK(k<=256);

    /* Same dimension, changed pattern: the actual shared-view rebind
     * path must keep matrix identity on success and on failure. */
    for(k=1;k<=256;k++)
    {
        CHECK(!lis_split_auto_session_create(&split));
        CHECK(!lis_split_auto_session_configure_class(split,LIS_AUTO_CLASS_SPD,1e-12,30,3));
        CHECK(!lis_split_auto_session_bind_i32(split,2,0,p2,NULL,0,diag,NULL,NULL));
        CHECK(!lis_split_auto_session_get_matrix(split,&old));
        lis_test_oom_begin(k);
        err=lis_split_auto_session_bind_i32(split,2,1,q2,j2,0,diag,offdiag,NULL);
        calls=lis_test_oom_calls();
        lis_test_oom_end();
        CHECK(!lis_split_auto_session_get_matrix(split,&now) && now==old);
        if(err)
        {
            CHECK(!lis_split_auto_session_solve(split,rhs,x,2));
        }
        else
        {
            CHECK(!lis_split_auto_session_solve(split,rhs2,x,2));
        }
        CHECK(fabs(x[0]-1)<1e-8 && fabs(x[1]-2)<1e-8);
        lis_split_auto_session_destroy(split);
        split=NULL;
        CHECK(lis_test_oom_live()==base);
        CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==bytes);
        if(calls<k){CHECK(!err);break;}
    }
    CHECK(k<=256);

    /* Sweep every logical allocation of fresh ordinary/certified solves.
     * Each ordinal gets an independent, fully configured session, since
     * previous attempts may have legitimately allocated persistent state.
     * Existing kernel-level OOM defects should be visible in this test
     * rather than silently excluded by assuming four allocation sites. */
    for(certified=0;certified<2;certified++)
    {
        for(k=1;k<=512;k++)
        {
            CHECK(!lis_sparse_auto_session_create(&sparse));
            CHECK(!lis_sparse_auto_session_configure_class(sparse,LIS_AUTO_CLASS_SPD,1e-12,30,3));
            CHECK(!lis_sparse_auto_session_bind(sparse,&desc));
            x[0]=x[1]=x[2]=-99;
            lis_test_oom_begin(k);
            if(certified)
                err=lis_sparse_auto_session_solve_certified(sparse,rhs,x,3,1e-10,
                    0,NULL,0,&report);
            else
                err=lis_sparse_auto_session_solve(sparse,rhs,x,3);
            calls=lis_test_oom_calls();
            lis_test_oom_end();
            if(err)
            {
                CHECK(x[0]==-99 && x[1]==-99 && x[2]==-99);
            }
            else
            {
                CHECK(fabs(x[0]-1)<1e-8 && fabs(x[1]-2)<1e-8 && fabs(x[2]-3)<1e-8);
            }
            /* A failure must also leave a usable or recoverable session.
             * Run without injection before destroying the session. */
            CHECK(!lis_sparse_auto_session_solve(sparse,rhs,x,3));
            CHECK(fabs(x[0]-1)<1e-8 && fabs(x[1]-2)<1e-8 && fabs(x[2]-3)<1e-8);
            lis_sparse_auto_session_destroy(sparse);
            sparse=NULL;
            CHECK(lis_test_oom_live()==base);
            CHECK(!lis_memory_get_payload_stats(&used,NULL,NULL,NULL) && used==bytes);
            if(calls<k){CHECK(!err);break;}
        }
        CHECK(k<=512);
    }
    puts("MANAGED_EMBEDDING_OOM PASS");
    return 0;
#endif
}

int main(int argc, char **argv)
{
    size_t base;
    if( lis_initialize(&argc,&argv)!=LIS_SUCCESS ) return 1;
    base=lis_test_oom_live();
    if(check_payload_fault_injection()!=0)return 1;
    if(check_payload_matrix_lifecycle()!=0)return 1;
    if(check_managed_embedding_oom()!=0)return 1;
    if( check_block("BSR",lis_matrix_malloc_bsr,base)!=0 ) return 1;
    if( check_block("BSC",lis_matrix_malloc_bsc,base)!=0 ) return 1;
    if( check_vbr(base)!=0 ) return 1;
    if( check_bsr_transpose_oom(base)!=0 ) return 1;
    puts("NATIVE_BLOCK_ALLOC_OOM_TESTS_PASSED");
    return lis_finalize()!=LIS_SUCCESS;
}
