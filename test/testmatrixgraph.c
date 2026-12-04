#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <math.h>
#include <string.h>
#include "lis_matrix_graph.h"
#include <stdio.h>
#ifdef _COMPLEX
#include <complex.h>
#endif

typedef struct { int unused; } USER_CTX;

static LIS_INT user_row(void *user_data, LIS_INT row, LIS_INT *nnz,
                        LIS_INT *cols, LIS_SCALAR *vals)
{
    LIS_INT need;
    (void)user_data;

    if(nnz==NULL || row<0 || row>=4) return LIS_ERR_ILL_ARG;

    /*
     * row 0: four repeated entries cancel algebraically -> isolated row 0.
     * row 1: three repeated entries for column 2 remain nonzero.
     * row 2: reverse edge to row 1.
     * row 3: isolated.
     */
    need = row==0 ? 4 : (row==1 ? 3 : (row==2 ? 1 : 0));

    if(cols==NULL && vals==NULL)
    {
        *nnz = need;
        return LIS_SUCCESS;
    }
    if((cols==NULL)!=(vals==NULL) || *nnz<need) return LIS_ERR_ILL_ARG;

    if(row==0)
    {
        cols[0] = 1; vals[0] = (LIS_SCALAR) 2.0;
        cols[1] = 1; vals[1] = (LIS_SCALAR)-2.0;
        cols[2] = 1; vals[2] = (LIS_SCALAR) 1.0;
        cols[3] = 1; vals[3] = (LIS_SCALAR)-1.0;
    }
    else if(row==1)
    {
        cols[0] = 2; vals[0] = (LIS_SCALAR)1.0;
        cols[1] = 2; vals[1] = (LIS_SCALAR)1.0;
        cols[2] = 2; vals[2] = (LIS_SCALAR)1.0;
    }
    else if(row==2)
    {
        cols[0] = 1; vals[0] = (LIS_SCALAR)3.0;
    }

    *nnz = need;
    return LIS_SUCCESS;
}

static int labels_same_partition(const LIS_INT *a, const LIS_INT *b, LIS_INT n)
{
    LIS_INT i,j;
    for(i=0;i<n;i++)
        for(j=0;j<n;j++)
            if((a[i]==a[j]) != (b[i]==b[j])) return 0;
    return 1;
}

static int check_distributed_rejection(void)
{
    LIS_MATRIX A = NULL;
    LIS_INT labels[4],count,first,last,i,err;
    int failed = 0;

    err = lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) return 1;
    err = lis_matrix_set_size(A,0,4);
    if(err) { lis_matrix_destroy(A); return 1; }

    if(A->nprocs==1)
    {
        lis_matrix_destroy(A);
        return 0;
    }

    lis_matrix_get_range(A,&first,&last);
    for(i=first;i<last;i++)
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,(LIS_SCALAR)1.0,A))
            failed = 1;

    if(!failed) err = lis_matrix_set_type(A,LIS_MATRIX_CSR);
    if(err) failed = 1;
    if(!failed) err = lis_matrix_assemble(A);
    if(err) failed = 1;

    if(!failed)
    {
        err = lis_matrix_connected_components(A,(LIS_REAL)0.0,labels,&count);
        if(err!=LIS_ERR_NOT_IMPLEMENTED)
        {
            fprintf(stderr,"distributed matrix was not rejected: err=%d\n",(int)err);
            failed = 1;
        }
    }

    lis_matrix_destroy(A);
    return failed;
}


#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int check_singularity_diagnostics(void)
{
    LIS_MATRIX a=NULL;
    LIS_VECTOR v=NULL,av=NULL;
    LIS_INT *ptr=NULL,*index=NULL,labels[8],flags[8],i,j,c,err=0;
    LIS_SCALAR *value=NULL,old;
    LIS_MATRIX_COMPONENT_DIAGNOSTIC_V1 components[8];
    LIS_MATRIX_SINGULARITY_REPORT_V1 report,saved;
    const LIS_INT rows[]={0,2,4,7,9,11,12,14,14};
    const LIS_INT cols[]={0,1,0,1,2,3,0,2,3,5,5,5,6,7};
    const LIS_SCALAR vals[]={1,-1,-1,1,2,-2,1e-8,-2,2,3,-3,1e-10,1e-12,1};
    LIS_REAL norm,expected;
    int failed=1,owned=0;
    if(sizeof(LIS_SCALAR)!=8)return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&a) ||
       lis_matrix_set_size(a,0,8) ||
       lis_matrix_malloc_csr(8,14,&ptr,&index,&value))goto done;
    memcpy(ptr,rows,sizeof(rows));
    memcpy(index,cols,sizeof(cols));
    memcpy(value,vals,sizeof(vals));
    err=lis_matrix_set_csr(14,ptr,index,value,a);
    if(err)goto done;
    owned=1;
    if(lis_matrix_assemble(a) || lis_vector_duplicate(a,&v) ||
       lis_vector_duplicate(a,&av))goto done;
    err=lis_matrix_diagnose_singularity_v1(a,1e-6,1e-12,1e-7,1e-8,
            labels,flags,components,&report);
    if(err || report.n!=8 || report.component_count!=5 ||
       report.zero_rows!=2 || report.zero_columns!=1 ||
       report.missing_diagonals!=2 || report.zero_diagonals!=2 ||
       report.small_rows!=1 || report.small_diagonals!=1 ||
       report.exact_indicators!=2 || report.near_indicators!=2 ||
       fabs(report.operator_scale-(4+1e-8))>1e-14)goto done;
    if(labels[0]!=labels[1] || labels[2]!=labels[3] ||
       labels[0]==labels[2] || labels[6]!=labels[7] ||
       flags[4]!=(LIS_SINGULAR_ZERO_ROW|LIS_SINGULAR_ZERO_COLUMN|
                 LIS_SINGULAR_MISSING_DIAG|LIS_SINGULAR_ZERO_DIAG) ||
       flags[5]!=LIS_SINGULAR_SMALL_ROW ||
       flags[6]!=LIS_SINGULAR_SMALL_DIAG ||
       flags[7]!=(LIS_SINGULAR_ZERO_ROW|LIS_SINGULAR_MISSING_DIAG|
                 LIS_SINGULAR_ZERO_DIAG))goto done;
    /* Independent matvec certification on the full physical operator,
     * including the graph-dropped coupling in a different component. */
    for(c=0;c<report.component_count;c++)
    {
        j=0;
        for(i=0;i<8;i++){v->value[i]=labels[i]==c?1:0;if(labels[i]==c)j++;}
        if(lis_matvec(a,v,av) || lis_vector_nrm2(av,&norm))goto done;
        expected=norm/(sqrt((double)j)*report.operator_scale);
        if(components[c].size!=j ||
           fabs(expected-components[c].indicator_defect)>1e-14)goto done;
    }
    if(components[labels[0]].indicator_class!=LIS_SINGULAR_INDICATOR_NEAR ||
       components[labels[2]].indicator_class!=LIS_SINGULAR_INDICATOR_EXACT ||
       components[labels[4]].indicator_class!=LIS_SINGULAR_INDICATOR_EXACT ||
       components[labels[6]].indicator_class!=LIS_SINGULAR_INDICATOR_OTHER)
        goto done;
    printf("NATIVE_SINGULARITY components=%d zero_rows=%d zero_columns=%d exact=%d near=%d PASS\n",
        (int)report.component_count,(int)report.zero_rows,(int)report.zero_columns,
        (int)report.exact_indicators,(int)report.near_indicators);
    /* Outputs must remain untouched for invalid or nonfinite input. */
    saved=report;labels[0]=-123;flags[0]=-456;components[0].size=-789;
    old=a->value[0];a->value[0]=NAN;
    err=lis_matrix_diagnose_singularity_v1(a,1e-6,1e-12,1e-7,1e-8,
        labels,flags,components,&report);
    a->value[0]=old;
    if(err!=LIS_BREAKDOWN || labels[0]!=-123 || flags[0]!=-456 ||
       components[0].size!=-789 || memcmp(&report,&saved,sizeof(report)))goto done;
    if(lis_matrix_diagnose_singularity_v1(a,INFINITY,1e-12,1e-7,1e-8,
        labels,flags,components,&report)!=LIS_ERR_ILL_ARG ||
       lis_matrix_diagnose_singularity_v1(a,0,1e-7,1e-12,1e-8,
        labels,flags,components,&report)!=LIS_ERR_ILL_ARG)goto done;
#ifdef LIS_TEST_OOM
    {
        size_t baseline,calls,target;
        baseline=lis_test_oom_live();
        lis_test_oom_begin(0);
        err=lis_matrix_diagnose_singularity_v1(a,1e-6,1e-12,1e-7,1e-8,
            labels,flags,components,&report);
        lis_test_oom_end();
        calls=lis_test_oom_calls();
        if(err || calls!=6 || lis_test_oom_live()!=baseline)goto done;
        for(target=1;target<=calls;target++)
        {
            labels[0]=-123;flags[0]=-456;components[0].size=-789;
            lis_test_oom_begin(target);
            err=lis_matrix_diagnose_singularity_v1(a,1e-6,1e-12,1e-7,1e-8,
                labels,flags,components,&report);
            lis_test_oom_end();
            if(err!=LIS_OUT_OF_MEMORY || lis_test_oom_live()!=baseline ||
               labels[0]!=-123 || flags[0]!=-456 || components[0].size!=-789)
                goto done;
        }
        printf("NATIVE_SINGULARITY OOM cleanup PASS (%zu sites)\n",calls);
    }
#endif
    /* Re-evaluate the same pattern after a numeric edit; no stale cache. */
    for(i=0;i<a->nnz;i++)a->value[i]=0;
    if(lis_matrix_mark_values_changed(a) ||
       lis_matrix_diagnose_singularity_v1(a,0,0,0,0,
           labels,flags,components,&report) ||
       report.component_count!=8 || report.zero_rows!=8 ||
       report.zero_columns!=8 || report.exact_indicators!=8 ||
       report.operator_scale!=0)goto done;
    puts("NATIVE_SINGULARITY duplicate cancellation, dropped coupling, zero operator and failure guards PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"NATIVE_SINGULARITY FAIL err=%d\n",(int)err);
    if(av)lis_vector_destroy(av);
    if(v)lis_vector_destroy(v);
    if(a)lis_matrix_destroy(a);
    if(!owned){lis_free(ptr);lis_free(index);lis_free(value);}
    return failed;
}
#endif

int main(int argc, char **argv)
{
    LIS_MATRIX A=NULL,C=NULL,U=NULL,O=NULL;
#ifdef _COMPLEX
    LIS_MATRIX Z=NULL;
#endif
    LIS_INT err,count,i;
    LIS_INT labels[4],labels_csc[4],labels_user[4];
    LIS_INT expected_csr[4] = {0,0,1,1};
    LIS_INT expected_user[4] = {0,1,1,2};
    USER_CTX ctx;
    int failed = 0;

    err = lis_initialize(&argc,&argv);
    if(err) return 1;

    failed |= check_distributed_rejection();
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    failed |= check_singularity_diagnostics();
#endif

    /* The remainder is a serial regression. */
    err = lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) failed = 1;
    if(!failed && A->nprocs!=1)
    {
        lis_matrix_destroy(A);
        lis_finalize();
        if(failed) return 1;
        printf("MATRIX_CONNECTED_COMPONENTS MPI_REJECTION PASSED\n");
        return 0;
    }
    if(!failed) err = lis_matrix_set_size(A,0,4);
    if(err) failed = 1;

    if(!failed)
    {
        for(i=0;i<4;i++)
            if(lis_matrix_set_value(LIS_INS_VALUE,i,i,(LIS_SCALAR)2.0,A)) failed=1;
        if(lis_matrix_set_value(LIS_INS_VALUE,0,1,(LIS_SCALAR)-1.0,A)) failed=1;
        if(lis_matrix_set_value(LIS_INS_VALUE,1,0,(LIS_SCALAR)-1.0,A)) failed=1;
        if(lis_matrix_set_value(LIS_INS_VALUE,2,3,(LIS_SCALAR)0.6,A)) failed=1;
        if(lis_matrix_set_value(LIS_INS_VALUE,3,2,(LIS_SCALAR)0.6,A)) failed=1;
    }
    if(!failed) err = lis_matrix_set_type(A,LIS_MATRIX_CSR);
    if(err) failed=1;
    if(!failed) err = lis_matrix_assemble(A);
    if(err) failed=1;

    /* Drop tolerance keeps 0.6 and 1.0 edges: two components. */
    if(!failed) err = lis_matrix_connected_components(A,(LIS_REAL)0.5,labels,&count);
    if(err || count!=2 || !labels_same_partition(labels,expected_csr,4))
    {
        fprintf(stderr,"CSR components mismatch: err=%d count=%d\n",(int)err,(int)count);
        failed=1;
    }

    /* A larger tolerance drops 0.6 but keeps 1.0: rows 2 and 3 isolate. */
    if(!failed) err = lis_matrix_connected_components(A,(LIS_REAL)0.75,labels,&count);
    if(err || count!=3)
    {
        fprintf(stderr,"drop-tolerance components mismatch: err=%d count=%d\n",(int)err,(int)count);
        failed=1;
    }

    if(!failed && lis_matrix_connected_components(A,(LIS_REAL)-1.0,labels,&count)!=LIS_ERR_ILL_ARG)
    {
        fprintf(stderr,"negative drop tolerance was not rejected\n");
        failed=1;
    }

    /* Another explicit storage format must use the normal conversion path. */
    if(!failed) err = lis_matrix_duplicate(A,&C);
    if(err) failed=1;
    if(!failed) err = lis_matrix_set_type(C,LIS_MATRIX_CSC);
    if(err) failed=1;
    if(!failed) err = lis_matrix_convert(A,C);
    if(err) failed=1;
    if(!failed) err = lis_matrix_connected_components(C,(LIS_REAL)0.5,labels_csc,&count);
    if(err || count!=2 || !labels_same_partition(labels_csc,expected_csr,4))
    {
        fprintf(stderr,"CSC conversion components mismatch: err=%d count=%d\n",(int)err,(int)count);
        failed=1;
    }

    /* USER path: repeated duplicates, cancellation and isolated rows. */
    if(!failed) err = lis_matrix_create(LIS_COMM_WORLD,&U);
    if(err) failed=1;
    if(!failed) err = lis_matrix_set_size(U,0,4);
    if(err) failed=1;
    if(!failed) err = lis_matrix_set_user(U,&ctx,NULL,NULL);
    if(err) failed=1;
    if(!failed) err = lis_matrix_set_user_row(U,user_row);
    if(err) failed=1;
    if(!failed) err = lis_matrix_connected_components(U,(LIS_REAL)0.0,labels_user,&count);
    if(err || count!=3 || !labels_same_partition(labels_user,expected_user,4))
    {
        fprintf(stderr,"USER duplicate components mismatch: err=%d count=%d\n",(int)err,(int)count);
        failed=1;
    }

#ifdef _COMPLEX
    if(!failed) err = lis_matrix_create(LIS_COMM_WORLD,&Z);
    if(err) failed=1;
    if(!failed) err = lis_matrix_set_size(Z,0,2);
    if(err) failed=1;
    if(!failed)
    {
        if(lis_matrix_set_value(LIS_INS_VALUE,0,0,(LIS_SCALAR)1.0,Z)) failed=1;
        if(lis_matrix_set_value(LIS_INS_VALUE,1,1,(LIS_SCALAR)1.0,Z)) failed=1;
        if(lis_matrix_set_value(LIS_INS_VALUE,0,1,(LIS_SCALAR)(0.0 + 0.75*I),Z)) failed=1;
    }
    if(!failed) err = lis_matrix_set_type(Z,LIS_MATRIX_CSR);
    if(err) failed=1;
    if(!failed) err = lis_matrix_assemble(Z);
    if(err) failed=1;
    if(!failed) err = lis_matrix_connected_components(Z,(LIS_REAL)0.5,labels,&count);
    if(err || count!=1)
    {
        fprintf(stderr,"complex magnitude components mismatch: err=%d count=%d\n",(int)err,(int)count);
        failed=1;
    }
#endif

    if(!failed)
    {
        err = lis_matrix_create_operator((LIS_SCALAR)1.0,A,(LIS_SCALAR)0.0,A,&O);
        if(err) failed=1;
    }
    if(!failed && lis_matrix_connected_components(O,(LIS_REAL)0.0,labels,&count)!=LIS_ERR_NOT_IMPLEMENTED)
    {
        fprintf(stderr,"operator components were not rejected\n");
        failed=1;
    }

    if(O) lis_matrix_destroy(O);
#ifdef _COMPLEX
    if(Z) lis_matrix_destroy(Z);
#endif
    if(U) lis_matrix_destroy(U);
    if(C) lis_matrix_destroy(C);
    if(A) lis_matrix_destroy(A);
    lis_finalize();

    if(failed)
    {
        fprintf(stderr,"MATRIX_CONNECTED_COMPONENTS FAILED\n");
        return 1;
    }

    printf("MATRIX_CONNECTED_COMPONENTS PASSED\n");
    return 0;
}
