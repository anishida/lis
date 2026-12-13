/* Native OOM tests exercising LIS ILU constructors and cleanup. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <stdint.h>
#include <stdio.h>

#ifndef LIS_TEST_OOM
#error "testoomilu requires --enable-oom-tests"
#endif

#define CHECK(expr) do { \
    if( !(expr) ) { \
        fprintf(stderr,"testoomilu:%d: %s failed\n",__LINE__,#expr); \
        return 1; \
    } \
} while(0)

static int test_create(size_t base)
{
    size_t i;
    LIS_MATRIX_ILU A;
    LIS_INT rc;
    for(i=1;i<=3;i++) {
        A=(LIS_MATRIX_ILU)(uintptr_t)1;
        lis_test_oom_begin(i);
        rc=lis_matrix_ilu_create(7,2,&A);
        lis_test_oom_end();
        CHECK(rc==LIS_OUT_OF_MEMORY && A==NULL);
        CHECK(lis_test_oom_calls()==i);
        CHECK(lis_test_oom_live()==base);
    }
    lis_test_oom_begin(0);
    rc=lis_matrix_ilu_create(7,2,&A);
    lis_test_oom_end();
    CHECK(rc==LIS_SUCCESS && A && A->nnz && A->index);
    CHECK(lis_test_oom_calls()==3);
    CHECK(A->n==7 && A->bs==2);
    CHECK(A->chunk==NULL && A->factor_blocks==0);
    CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
    CHECK(lis_test_oom_live()==base);
    puts("ILU constructor: three failure paths and success passed");
    return 0;
}

static int test_vr(size_t base)
{
    size_t i;
    LIS_MATRIX_ILU A;
    LIS_INT rc;
    for(i=1;i<=2;i++) {
        CHECK(lis_matrix_ilu_create(7,2,&A)==LIS_SUCCESS);
        lis_test_oom_begin(i);
        rc=lis_matrix_ilu_setVR(A);
        lis_test_oom_end();
        CHECK(rc==LIS_OUT_OF_MEMORY);
        CHECK(A->bsz==NULL && A->values==NULL);
        CHECK(lis_test_oom_calls()==i);
        CHECK(lis_test_oom_live()==base+3);
        CHECK(lis_matrix_ilu_setVR(A)==LIS_SUCCESS);
        CHECK(A->bsz && A->values);
        CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
        CHECK(lis_test_oom_live()==base);
    }
    puts("ILU variable blocks: two failure paths and retry passed");
    return 0;
}


static int test_arena(size_t base)
{
    LIS_MATRIX_ILU A=NULL;
    LIS_ILU_ARENA_CURSOR cursor={0};
    LIS_INT rc,i;
    size_t held;
    CHECK(lis_matrix_ilu_create(7,1,&A)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_setCR(A)==LIS_SUCCESS);
    held=lis_test_oom_live();
    cursor.target=3;
    lis_test_oom_begin(1);
    rc=lis_matrix_ilu_arena_row(A,&cursor,0,2);
    lis_test_oom_end();
    CHECK(rc==LIS_OUT_OF_MEMORY && A->chunk==NULL);
    CHECK(!A->nnz[0] && !A->index[0] && !A->value[0]);
    CHECK(lis_test_oom_live()==held);
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,0,2)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,1,1)==LIS_SUCCESS);
    CHECK(lis_test_oom_live()==held+1);
    CHECK(A->index[1]==A->index[0]+2 && A->value[1]==A->value[0]+2);
    A->index[0][0]=3; A->value[0][0]=(LIS_SCALAR)1.25;
    lis_test_oom_begin(1);
    rc=lis_matrix_ilu_arena_row(A,&cursor,2,4);
    lis_test_oom_end();
    CHECK(rc==LIS_OUT_OF_MEMORY && !A->nnz[2]);
    CHECK(lis_test_oom_live()==held+1);
    CHECK(A->index[0][0]==3 && A->value[0][0]==(LIS_SCALAR)1.25);
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,2,4)==LIS_SUCCESS);
    for(i=0;i<4;i++) {
        A->index[2][i]=i;
        A->value[2][i]=(LIS_SCALAR)(2+i);
    }
    CHECK(lis_test_oom_live()==held+2);
    CHECK(lis_matrix_ilu_realloc(2,5,A)==LIS_ERR_NOT_IMPLEMENTED);
    CHECK(lis_matrix_ilu_premalloc(2,A)==LIS_ERR_NOT_IMPLEMENTED);
    CHECK(A->index[0][0]==3 && A->value[0][0]==(LIS_SCALAR)1.25);
    CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
    CHECK(lis_test_oom_live()==base);
    puts("ILU scalar arena: rollover, OOM, retry and destruction passed");
    return 0;
}


#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int test_factor_export(size_t base)
{
    LIS_MATRIX_ILU A=NULL;
    LIS_ILU_ARENA_CURSOR cursor={0};
    LIS_ILU_CSR_EXPORT v={0};
    size_t i,held;
    LIS_INT rc;
    CHECK(lis_matrix_ilu_create(5,1,&A)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_setCR(A)==LIS_SUCCESS);
    cursor.target=3;
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,0,2)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,1,1)==LIS_SUCCESS);
    A->index[0][0]=4;A->index[0][1]=2;A->index[1][0]=3;
    A->value[0][0]=1.25;A->value[0][1]=-2.5;A->value[1][0]=3.0;
    held=lis_test_oom_live();
    for(i=1;i<=3;i++) {
        lis_test_oom_begin(i);
        rc=lis_matrix_ilu_export_csr(A,1,&v);
        lis_test_oom_end();
        CHECK(rc==LIS_OUT_OF_MEMORY && !v.n && !v.ptr && !v.index && !v.value);
        CHECK(lis_test_oom_live()==held);
    }
    CHECK(lis_matrix_ilu_export_csr(A,1,&v)==LIS_SUCCESS);
    CHECK(v.n==5 && v.nnz==3 && v.ptr[0]==0 && v.ptr[1]==2 && v.ptr[5]==3);
    CHECK(v.index[0]==4 && v.index[1]==2 && v.value[1]==-2.5);
    CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
    CHECK(v.index[2]==3 && v.value[0]==1.25);
    lis_matrix_ilu_export_destroy(&v);
    CHECK(lis_test_oom_live()==base);
    puts("ILU compact factor export: failure and independent ownership passed");
    return 0;
}
#endif

#if !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(USE_MPI)
static int test_direct_ras_oom(size_t base)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT *ptr=NULL,*ind=NULL,rc;
    LIS_SCALAR *val=NULL;
    size_t held,calls,i;
#ifdef _OPENMP
    int previous=omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    if(sizeof(LIS_SCALAR)!=sizeof(double)) {
#ifdef _OPENMP
        omp_set_num_threads(previous);
#endif
        return 0;
    }
    CHECK(lis_matrix_create(LIS_COMM_WORLD,&A)==LIS_SUCCESS);
    CHECK(lis_matrix_set_size(A,0,4)==LIS_SUCCESS);
    CHECK(lis_matrix_malloc_csr(4,8,&ptr,&ind,&val)==LIS_SUCCESS);
    for(i=0;i<4;i++) {
        ptr[i]=2*i;
        ind[2*i]=(i/2)*2; ind[2*i+1]=(i/2)*2+1;
        val[2*i]=(i%2)?-1:4; val[2*i+1]=(i%2)?4:-1;
    }
    ptr[4]=8;
    CHECK(lis_matrix_set_csr(8,ptr,ind,val,A)==LIS_SUCCESS);
    CHECK(lis_matrix_assemble(A)==LIS_SUCCESS);
    CHECK(lis_solver_create(&s)==LIS_SUCCESS);
    CHECK(lis_solver_set_matrix(A,s)==LIS_SUCCESS);
    CHECK(lis_solver_set_option("-i fgmres -p ilut -scale none -ilutp 1 "
        "-ilutp_full 1 -ilutp_threshold 1 -ilut_ras_domains 2 "
        "-ilut_ras_overlap 0 -ilut_ras_view 1 -ilut_schur 0",s)==LIS_SUCCESS);
    held=lis_test_oom_live();
    lis_test_oom_begin(0);
    rc=lis_precon_create(s,&pc);
    lis_test_oom_end();
    calls=lis_test_oom_calls();
    CHECK(rc==LIS_SUCCESS && pc && calls>0);
    lis_precon_destroy(pc); pc=NULL;
    CHECK(lis_test_oom_live()==held);
    for(i=1;i<=calls;i++) {
        lis_test_oom_begin(i);
        rc=lis_precon_create(s,&pc);
        lis_test_oom_end();
        if(rc==LIS_SUCCESS) { CHECK(pc!=NULL); lis_precon_destroy(pc); }
        else { CHECK(rc==LIS_OUT_OF_MEMORY && pc==NULL); }
        pc=NULL;
        CHECK(lis_test_oom_live()==held);
    }
    lis_solver_destroy(s);
    lis_matrix_destroy(A);
#ifdef _OPENMP
    omp_set_num_threads(previous);
#endif
    CHECK(lis_test_oom_live()==base);
    printf("Direct RAS: %zu tracked allocation failure cases passed\n",calls);
    return 0;
}
/* Sweep tracked allocations for both ordinary block ILUT and overlapping RAS.
 * Reuse the same matrix and solver after each failure. */
static int test_block_ilut_oom(size_t base)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT *ptr=NULL,*ind=NULL,rc;
    LIS_SCALAR *val=NULL;
    size_t i,j,k,held,calls;
    const char *opts[]={"-p ilut -scale none","-p ilut-ras -scale none -ilutras_budget 0.5",
        "-p ilut -scale none -ilut_rcm 1 -ilut_row_scale 1 -ilut_equil 1 -ilutp 1 -ilutp_threshold 1"};
#ifdef _OPENMP
    int previous=omp_get_max_threads();
    omp_set_num_threads(2);
#endif
    CHECK(lis_matrix_create(LIS_COMM_WORLD,&A)==LIS_SUCCESS);
    CHECK(lis_matrix_set_size(A,0,8)==LIS_SUCCESS);
    CHECK(lis_matrix_malloc_csr(8,22,&ptr,&ind,&val)==LIS_SUCCESS);
    for(i=0,j=0;i<8;i++) {
        ptr[i]=j;
        if(i) {ind[j]=i-1;val[j++]=-1;}
        ind[j]=i;val[j++]=4;
        if(i<7) {ind[j]=i+1;val[j++]=-1;}
    }
    ptr[8]=j;
    CHECK(lis_matrix_set_csr(j,ptr,ind,val,A)==LIS_SUCCESS);
    CHECK(lis_matrix_assemble(A)==LIS_SUCCESS);
    CHECK(lis_solver_create(&s)==LIS_SUCCESS);
    CHECK(lis_solver_set_matrix(A,s)==LIS_SUCCESS);
    for(k=0;k<sizeof(opts)/sizeof(opts[0]);k++) {
        CHECK(lis_solver_set_option((char *)opts[k],s)==LIS_SUCCESS);
        held=lis_test_oom_live();
        lis_test_oom_begin(0);
        rc=lis_precon_create(s,&pc);
        lis_test_oom_end();
        calls=lis_test_oom_calls();
        CHECK(rc==LIS_SUCCESS && pc && calls>0);
        lis_precon_destroy(pc); pc=NULL;
        CHECK(lis_test_oom_live()==held);
        for(i=1;i<=calls;i++) {
            lis_test_oom_begin(i);
            rc=lis_precon_create(s,&pc);
            lis_test_oom_end();
            CHECK(rc==LIS_OUT_OF_MEMORY && pc==NULL);
            CHECK(lis_test_oom_live()==held);
        }
        CHECK(lis_precon_create(s,&pc)==LIS_SUCCESS && pc);
        lis_precon_destroy(pc); pc=NULL;
        CHECK(lis_test_oom_live()==held);
        printf("Block ILUT%s: %zu tracked allocation failures and retry PASS\n",k==1?"RAS":k==2?" explicit switches":"",calls);
    }
    lis_solver_destroy(s); lis_matrix_destroy(A);
#ifdef _OPENMP
    omp_set_num_threads(previous);
#endif
    CHECK(lis_test_oom_live()==base);
    return 0;
}

#endif


static int test_private_arena(size_t base)
{
    LIS_MATRIX_ILU A=NULL;
    LIS_ILU_ARENA_CURSOR c[4]={{0}};
    LIS_INT errors[4]={0},i,j,rc;
    size_t held;
    CHECK(lis_matrix_ilu_create(16,1,&A)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_setCR(A)==LIS_SUCCESS);
    held=lis_test_oom_live();
    /* Independent cursors may fill disjoint rows without touching A->chunk. */
    for(i=0;i<4;i++){c[i].target=3;c[i].deferred=1;}
#ifdef _OPENMP
    #pragma omp parallel for private(j,rc) schedule(static)
#endif
    for(i=0;i<4;i++) {
        for(j=0;j<4;j++) {
            LIS_INT row=4*i+j;
            rc=lis_matrix_ilu_arena_row(A,&c[i],row,2);
            if(rc){errors[i]=rc;break;}
            A->index[row][0]=row;
            A->value[row][0]=(LIS_SCALAR)(row+1);
        }
    }
    CHECK(!A->chunk);
    for(i=0;i<4;i++) lis_matrix_ilu_arena_finish(&c[i]);
    for(i=0;i<4;i++) CHECK(!errors[i]);
    for(i=0;i<16;i++) CHECK(A->index[i][0]==i && A->value[i][0]==(LIS_SCALAR)(i+1));
    CHECK(lis_test_oom_live()==held+16);
    CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
    CHECK(lis_test_oom_live()==base);
    /* Failure after a successful private allocation: attach before cleanup. */
    CHECK(lis_matrix_ilu_create(4,1,&A)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_setCR(A)==LIS_SUCCESS);
    c[0].target=2;c[0].deferred=1;
    CHECK(lis_matrix_ilu_arena_row(A,&c[0],0,2)==LIS_SUCCESS);
    lis_test_oom_begin(1);
    rc=lis_matrix_ilu_arena_row(A,&c[0],1,2);
    lis_test_oom_end();
    CHECK(rc==LIS_OUT_OF_MEMORY && !A->chunk);
    lis_matrix_ilu_arena_finish(&c[0]);
    CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
    CHECK(lis_test_oom_live()==base);
    puts("Private factor arena: disjoint cursors and OOM cleanup passed");
    return 0;
}

int main(int argc,char **argv)
{
    size_t base;
    if( lis_initialize(&argc,&argv)!=LIS_SUCCESS ) return 1;
    base=lis_test_oom_live();
    if( test_create(base)!=0 ) return 1;
    if( test_vr(base)!=0 ) return 1;
    if( test_arena(base)!=0 ) return 1;
    if( test_private_arena(base)!=0 ) return 1;
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if( test_factor_export(base)!=0 ) return 1;
#endif
#if !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(USE_MPI)
    if(test_direct_ras_oom(base)) return 1;
    if(test_block_ilut_oom(base)) return 1;
#endif
    puts("NATIVE_ILU_OOM_TESTS_PASSED");
    return lis_finalize()!=LIS_SUCCESS;
}
