#include "lislib.h"
#include <math.h>
#include <stdio.h>

#if defined(_COMPLEX) || defined(USE_COMPLEX) || defined(USE_MPI)
int main(int argc,char **argv)
{
    (void)argc; (void)argv;
    fprintf(stderr,"testilutras: SKIP (real, non-MPI build only)\n");
    return 77;
}
#else

static int failures = 0;

#define CHECK(cond,...) \
    do { \
        if(!(cond)) \
        { \
            failures++; \
            fprintf(stderr,"FAIL %s:%d: ",__FILE__,__LINE__); \
            fprintf(stderr,__VA_ARGS__); \
            fprintf(stderr,"\n"); \
        } \
    } while(0)

static LIS_INT nthreads(void)
{
#ifdef _OPENMP
    return (LIS_INT)omp_get_max_threads();
#else
    return 1;
#endif
}

/* kind 0: 2D convection-diffusion, 1: tridiagonal, 2: tridiagonal cut every bs rows, 3: [[0,1],[1,0]], 4: dense */
static LIS_INT build_matrix(LIS_INT n,int kind,LIS_INT bs,LIS_INT type,LIS_MATRIX *A)
{
    LIS_INT err,i,m;
    *A = NULL;
    err = lis_matrix_create(LIS_COMM_WORLD,A); if(err) return err;
    err = lis_matrix_set_size(*A,0,n);         if(err) return err;
    if(kind==0)
    {
        m = (LIS_INT)(sqrt((double)n)+0.5);
        for(i=0;i<n;i++)
        {
            LIS_INT r = i/m, c = i%m;
            err = lis_matrix_set_value(LIS_INS_VALUE,i,i,4.5,*A); if(err) return err;
            if(c>0)   { err = lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.3,*A); if(err) return err; }
            if(c<m-1) { err = lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.7,*A); if(err) return err; }
            if(r>0)   { err = lis_matrix_set_value(LIS_INS_VALUE,i,i-m,-1.2,*A); if(err) return err; }
            if(r<m-1) { err = lis_matrix_set_value(LIS_INS_VALUE,i,i+m,-0.8,*A); if(err) return err; }
        }
    }
    else if(kind==4)
    {
        for(i=0;i<n;i++)
        {
            LIS_INT j;
            for(j=0;j<n;j++)
            {
                err = lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j ? (double)n : -1.0/(1.0+(double)(i>j?i-j:j-i)),*A);
                if(err) return err;
            }
        }
    }
    else if(kind==3)
    {
        err = lis_matrix_set_value(LIS_INS_VALUE,0,1,1.0,*A); if(err) return err;
        err = lis_matrix_set_value(LIS_INS_VALUE,1,0,1.0,*A); if(err) return err;
    }
    else
    {
        for(i=0;i<n;i++)
        {
            err = lis_matrix_set_value(LIS_INS_VALUE,i,i,4.0,*A); if(err) return err;
            if(i>0 && (kind==1 || i%bs!=0))
            { err = lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,*A); if(err) return err; }
            if(i<n-1 && (kind==1 || (i+1)%bs!=0))
            { err = lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1.0,*A); if(err) return err; }
        }
    }
    err = lis_matrix_set_type(*A,type); if(err) return err;
    return lis_matrix_assemble(*A);
}

/* solves A x = A*1; returns the lis_solve code, the iterations, max |x-1| and x */
static LIS_INT solve(LIS_MATRIX A,LIS_INT n,const char *opt,LIS_INT *iters,double *err_inf,double *xout)
{
    LIS_VECTOR one=NULL,b=NULL,x=NULL;
    LIS_SOLVER s=NULL;
    LIS_INT ret,i,it=0;
    double e = 0.0;
    lis_vector_duplicate(A,&one); lis_vector_duplicate(A,&b); lis_vector_duplicate(A,&x);
    lis_vector_set_all(1.0,one);
    lis_matvec(A,one,b);
    lis_vector_set_all(0.0,x);
    lis_solver_create(&s);
    ret = lis_solver_set_option((char *)opt,s);
    if(ret==LIS_SUCCESS) ret = lis_solve(A,b,x,s);
    lis_solver_get_iter(s,&it);
    for(i=0;i<n;i++)
    {
        double d = fabs((double)x->value[i]-1.0);
        if(!(d<=e)) e = d;
        if(xout) xout[i] = (double)x->value[i];
    }
    if(iters)   *iters   = it;
    if(err_inf) *err_inf = e;
    lis_solver_destroy(s);
    lis_vector_destroy(one); lis_vector_destroy(b); lis_vector_destroy(x);
    return ret;
}

static LIS_INT make_precon(LIS_MATRIX A,const char *opt,LIS_SOLVER *s,LIS_PRECON *p)
{
    LIS_INT err;
    *s = NULL; *p = NULL;
    err = lis_solver_create(s); if(err) return err;
    (*s)->A = A;
    err = lis_solver_set_option((char *)opt,*s);
    if(err) { lis_solver_destroy(*s); *s = NULL; return err; }
    err = lis_precon_create(*s,p);
    if(err)
    {
        *p = NULL;
        lis_solver_destroy(*s); *s = NULL;
        return err;
    }
    (*s)->precon = *p;
    return LIS_SUCCESS;
}

static void free_precon(LIS_SOLVER s,LIS_PRECON p)
{
    if(s) s->precon = NULL;
    if(p) lis_precon_destroy(p);
    if(s) lis_solver_destroy(s);
}

static void test_defaults(void)
{
    LIS_SOLVER s = NULL;
    lis_solver_create(&s);
    CHECK(fabs((double)s->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN]-0.05)<1e-15,
          "default -iluc_drop is %g, expected 0.05",
          (double)s->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN]);
    CHECK(fabs((double)s->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN]-5.0)<1e-15,
          "default -iluc_rate is %g, expected 5",
          (double)s->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN]);
    CHECK(fabs((double)s->params[LIS_PARAMS_ILUTRAS_BUDGET-LIS_OPTIONS_LEN]-0.5)<1e-15,
          "default -ilutras_budget is %g, expected 0.5",
          (double)s->params[LIS_PARAMS_ILUTRAS_BUDGET-LIS_OPTIONS_LEN]);
    CHECK(lis_solver_set_option("-p ilut-ras -ilutras_budget 0.3",s)==LIS_SUCCESS,
          "-p ilut-ras -ilutras_budget 0.3 rejected");
    CHECK(s->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILUTRAS,
          "-p ilut-ras did not select LIS_PRECON_TYPE_ILUTRAS");
    CHECK(fabs((double)s->params[LIS_PARAMS_ILUTRAS_BUDGET-LIS_OPTIONS_LEN]-0.3)<1e-15,
          "-ilutras_budget 0.3 stored as %g",
          (double)s->params[LIS_PARAMS_ILUTRAS_BUDGET-LIS_OPTIONS_LEN]);
    lis_solver_destroy(s);
}

static void test_converge(const char *prec)
{
    static const char *solvers[] = {"bicg","bicgstab","gmres","fgmres"};
    int k;
    LIS_MATRIX A = NULL;
    char opt[256];
    LIS_INT it,ret;
    double e;
    if(build_matrix(576,0,0,LIS_MATRIX_CSR,&A)) { CHECK(0,"matrix build"); return; }
    for(k=0;k<4;k++)
    {
        snprintf(opt,sizeof(opt),"-i %s -p %s -tol 1e-12 -maxiter 500 -scale none",solvers[k],prec);
        ret = solve(A,576,opt,&it,&e,NULL);
        CHECK(ret==LIS_SUCCESS && e<1e-8,"%s, %s: ret=%d iterations=%d error=%g",
              prec,solvers[k],(int)ret,(int)it,e);
    }
    lis_matrix_destroy(A);
}

static void test_formats(const char *prec)
{
    /* DIA and BiCG on JAD fail in upstream independently of the preconditioner */
    static const LIS_INT types[] = {LIS_MATRIX_CSR,LIS_MATRIX_CSC,LIS_MATRIX_MSR,
                                    LIS_MATRIX_JAD,LIS_MATRIX_ELL,LIS_MATRIX_COO};
    static const char *names[] = {"CSR","CSC","MSR","JAD","ELL","COO"};
    int k,sv;
    char opt[256];
    for(k=0;k<6;k++)
    {
        LIS_MATRIX A = NULL;
        if(build_matrix(400,0,0,types[k],&A)) { CHECK(0,"%s matrix build",names[k]); continue; }
        for(sv=0;sv<2;sv++)
        {
            LIS_INT it,ret;
            double e;
            if(sv && types[k]==LIS_MATRIX_JAD) continue;
            snprintf(opt,sizeof(opt),"-i %s -p %s -tol 1e-12 -maxiter 500 -scale none",sv?"bicg":"bicgstab",prec);
            ret = solve(A,400,opt,&it,&e,NULL);
            CHECK(ret==LIS_SUCCESS && e<1e-8,"%s, %s matrix, %s: ret=%d error=%g",
                  prec,names[k],sv?"bicg":"bicgstab",(int)ret,e);
        }
        lis_matrix_destroy(A);
    }
}

/* blocks without coupling have exact factors, so one application solves the system */
static void test_exact_apply(const char *prec)
{
    LIS_MATRIX A = NULL;
    LIS_SOLVER s = NULL;
    LIS_PRECON p = NULL;
    LIS_VECTOR truth = NULL,b = NULL,x = NULL;
    LIS_INT i,n = 16*nthreads();
    char opt[128];
    double e = 0.0;
    if(build_matrix(n,2,16,LIS_MATRIX_CSR,&A)) { CHECK(0,"matrix build"); return; }
    lis_vector_duplicate(A,&truth); lis_vector_duplicate(A,&b); lis_vector_duplicate(A,&x);
    for(i=0;i<n;i++) truth->value[i] = sin(1.0+0.37*(double)i) + 2.0;
    lis_matvec(A,truth,b);
    snprintf(opt,sizeof(opt),"-p %s -scale none",prec);
    if(make_precon(A,opt,&s,&p)==LIS_SUCCESS)
    {
        lis_vector_set_all(0.0,x);
        CHECK(lis_psolve(s,b,x)==LIS_SUCCESS,"%s psolve failed",prec);
        for(i=0;i<n;i++) e = fmax(e,fabs((double)x->value[i]-(double)truth->value[i]));
        CHECK(e<1e-12,"%s: one application is not exact: max error %g",prec,e);
        free_precon(s,p);
    }
    else CHECK(0,"%s: precon create failed",prec);
    lis_vector_destroy(truth); lis_vector_destroy(b); lis_vector_destroy(x);
    lis_matrix_destroy(A);
}

static void test_adjoint(const char *prec)
{
    LIS_MATRIX A = NULL;
    LIS_SOLVER s = NULL;
    LIS_PRECON p = NULL;
    LIS_VECTOR u = NULL,v = NULL,mu = NULL,mtv = NULL;
    LIS_INT i;
    double a = 0.0,b = 0.0,scale;
    char opt[128];
    snprintf(opt,sizeof(opt),"-p %s -scale none",prec);
    if(build_matrix(576,0,0,LIS_MATRIX_CSR,&A)) { CHECK(0,"matrix build"); return; }
    if(make_precon(A,opt,&s,&p)!=LIS_SUCCESS) { CHECK(0,"%s precon create failed",prec); lis_matrix_destroy(A); return; }
    lis_vector_duplicate(A,&u); lis_vector_duplicate(A,&v);
    lis_vector_duplicate(A,&mu); lis_vector_duplicate(A,&mtv);
    for(i=0;i<576;i++)
    {
        u->value[i] = cos(0.31*(double)i) + 0.5;
        v->value[i] = sin(0.17*(double)i) - 0.25;
    }
    CHECK(lis_psolve(s,u,mu)==LIS_SUCCESS,"%s psolve failed",prec);
    CHECK(lis_psolveh(s,v,mtv)==LIS_SUCCESS,"%s psolveh failed",prec);
    for(i=0;i<576;i++)
    {
        a += (double)mu->value[i]*(double)v->value[i];
        b += (double)u->value[i]*(double)mtv->value[i];
    }
    scale = fabs(a)>fabs(b) ? fabs(a) : fabs(b);
    CHECK(fabs(a-b)<=1e-12*(scale>1.0?scale:1.0),"%s: <M^-1 u,v>=%.15g but <u,M^-H v>=%.15g",prec,a,b);
    lis_vector_destroy(u); lis_vector_destroy(v);
    lis_vector_destroy(mu); lis_vector_destroy(mtv);
    free_precon(s,p);
    lis_matrix_destroy(A);
}

/* Reuse one factor with a smaller and a larger OpenMP team. */
#ifdef _OPENMP
static void test_logical_blocks(const char *prec,LIS_INT precision)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON p=NULL;
    LIS_VECTOR b=NULL,x=NULL,h=NULL;
    LIS_SCALAR ref[64],adj[64];
#ifdef USE_QUAD_PRECISION
    LIS_SCALAR ref_lo[64],adj_lo[64];
#endif
    int previous=omp_get_max_threads(),threads[]={1,3,4},k,ok=1;
    LIS_INT i;
    char opt[128];
    omp_set_num_threads(2);
    if(build_matrix(64,0,0,LIS_MATRIX_CSR,&A)) { ok=0; goto done; }
    snprintf(opt,sizeof(opt),"-p %s -scale none%s",prec,
             precision==LIS_PRECISION_DEFAULT ? "" : " -f quad");
    if(make_precon(A,opt,&s,&p) ||
       lis_vector_duplicateex(precision,A,&b) || lis_vector_duplicateex(precision,A,&x) ||
       lis_vector_duplicateex(precision,A,&h)) { ok=0; goto done; }
    if(!p->L || p->L->factor_blocks!=2 || p->U->factor_blocks!=2) { ok=0; goto done; }
    for(i=0;i<64;i++) {
        b->value[i]=sin(0.13*i)+1.0;
#ifdef USE_QUAD_PRECISION
        if(precision!=LIS_PRECISION_DEFAULT) b->value_lo[i]=ldexp(0.125*sin(0.21*i),-53);
#endif
    }
    if(lis_psolve(s,b,x) || lis_psolveh(s,b,h)) { ok=0; goto done; }
    for(i=0;i<64;i++) {
        ref[i]=x->value[i];adj[i]=h->value[i];
#ifdef USE_QUAD_PRECISION
        if(precision!=LIS_PRECISION_DEFAULT) {ref_lo[i]=x->value_lo[i];adj_lo[i]=h->value_lo[i];}
#endif
    }
    for(k=0;k<3;k++) {
        omp_set_num_threads(threads[k]);
        if(lis_psolve(s,b,x) || lis_psolveh(s,b,h)) { ok=0; goto done; }
        for(i=0;i<64;i++) {
            if(!(fabs(x->value[i]-ref[i])<=1e-14) ||
               !(fabs(h->value[i]-adj[i])<=1e-14)) { ok=0; goto done; }
#ifdef USE_QUAD_PRECISION
            if(precision!=LIS_PRECISION_DEFAULT &&
               (x->value_lo[i]!=ref_lo[i] || h->value_lo[i]!=adj_lo[i])) {ok=0;goto done;}
#endif
        }
    }
done:
    omp_set_num_threads(previous);
    lis_vector_destroy(b); lis_vector_destroy(x); lis_vector_destroy(h);
    free_precon(s,p); lis_matrix_destroy(A);
    CHECK(ok,"%s logical block apply/adjoint changed with team size",prec);
    if(ok) printf("%sILUT logical blocks %s setup=2 apply=1/3/4 PASS\n",
                  precision==LIS_PRECISION_DEFAULT ? "" : "QUAD ",prec);
}
#endif

/* A raw CSR fixture bypasses RCO's duplicate merging. */
static void test_duplicate_entry(const char *prec)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON p=NULL;
    LIS_INT *ptr=NULL,*ind=NULL,rc;
    LIS_SCALAR *val=NULL;
    int ok=0,owned=0;
    char opt[96];
#ifdef _OPENMP
    int previous=omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_matrix_set_size(A,0,2) || lis_matrix_malloc_csr(2,5,&ptr,&ind,&val)) goto done;
    ptr[0]=0;ptr[1]=3;ptr[2]=5;
    ind[0]=0;ind[1]=1;ind[2]=1;ind[3]=0;ind[4]=1;
    val[0]=4;val[1]=-0.5;val[2]=-0.5;val[3]=-1;val[4]=4;
    if(lis_matrix_set_csr(5,ptr,ind,val,A)) goto done;
    owned=1;
    if(lis_matrix_assemble(A)) goto done;
    snprintf(opt,sizeof(opt),"-p %s -scale none",prec);
    rc=make_precon(A,opt,&s,&p);
    ok=(rc==LIS_ERR_ILL_ARG && p==NULL);
done:
    if(!owned) lis_free2(3,ptr,ind,val);
    free_precon(s,p);lis_matrix_destroy(A);
#ifdef _OPENMP
    omp_set_num_threads(previous);
#endif
    CHECK(ok,"%s did not reject duplicate in-block off-diagonal entries",prec);
    if(ok) printf("ILUT duplicate in-block entry %s PASS\n",prec);
}

static LIS_INT count_in(const LIS_INT *list,LIS_INT n,LIS_INT value)
{
    LIS_INT i,c = 0;
    for(i=0;i<n;i++) if(list[i]==value) c++;
    return c;
}

/* 16 rows per block; a block takes at most (int)(budget*16) rows of the other blocks it is coupled to */
static void test_structure(int kind)
{
    static const double budgets[] = {0.0,0.05,0.1,0.2,0.5,0.9};
    LIS_MATRIX A = NULL;
    LIS_SOLVER s = NULL;
    LIS_PRECON p = NULL;
    LIS_INT nb = nthreads(),n = 16*nb,b,f,i;
    int cfg;
    char opt[128];

    if(nb<2 || (kind==4 && nb>32)) return;
    if(build_matrix(n,kind,0,LIS_MATRIX_CSR,&A)) { CHECK(0,"matrix build"); return; }

    if(make_precon(A,"-p ilut -scale none",&s,&p)==LIS_SUCCESS)
    {
        CHECK(p->rptr==NULL,"ilut: unexpected ring map");
        for(b=0;b<=nb;b++) CHECK(p->bptr[b]==16*b,"ilut: bptr[%d]=%d",(int)b,(int)p->bptr[b]);
        for(b=0;b<nb;b++)
            for(f=p->bptr[b];f<p->bptr[b+1];f++)
                CHECK(p->bindex[f]>=16*b && p->bindex[f]<16*(b+1),
                      "ilut: factor row %d of block %d comes from row %d",(int)f,(int)b,(int)p->bindex[f]);
        for(i=0;i<n;i++)
            CHECK(count_in(p->bindex,n,i)==1,"ilut: row %d appears %d times",(int)i,(int)count_in(p->bindex,n,i));
        free_precon(s,p);
    }
    else CHECK(0,"ilut precon create failed");

    for(cfg=0;cfg<6;cfg++)
    {
        double bud = budgets[cfg]<0.05 ? 0.05 : (budgets[cfg]>0.5 ? 0.5 : budgets[cfg]);
        LIS_INT cap = (LIS_INT)(bud*16),total = 0;
        snprintf(opt,sizeof(opt),"-p ilut-ras -ilutras_budget %g -scale none",budgets[cfg]);
        if(make_precon(A,opt,&s,&p)!=LIS_SUCCESS) { CHECK(0,"budget %g: create failed",budgets[cfg]); continue; }
        for(b=0;b<nb;b++)
        {
            LIS_INT want = kind==4 ? n-16 : (b>0)+(b<nb-1),ring = want<cap ? want : cap,owned = 0,nr = 0;
            for(f=p->bptr[b];f<p->bptr[b+1];f++)
            {
                if(p->bindex[f]>=16*b && p->bindex[f]<16*(b+1)) owned++;
                else nr++;
                if(kind==4 && b==0 && p->bindex[f]>=16)
                    CHECK(p->bindex[f]<16+ring,"budget %g: ring row %d is not among the most coupled",
                          budgets[cfg],(int)p->bindex[f]);
            }
            CHECK(owned==16 && nr==ring,"kind %d, budget %g, block %d: %d owned and %d ring rows, expected 16 and %d",
                  kind,budgets[cfg],(int)b,(int)owned,(int)nr,(int)ring);
            total += ring;
        }
        CHECK(p->bptr[nb]==n+total,"budget %g: %d factor rows, expected %d",budgets[cfg],(int)p->bptr[nb],(int)(n+total));
        for(i=0;i<n;i++)
        {
            LIS_INT own = p->rindex[p->rptr[i]];
            CHECK(own>=p->bptr[i/16] && own<p->bptr[i/16+1] && p->bindex[own]==i,
                  "budget %g: row %d has no owned copy in its block",budgets[cfg],(int)i);
        }
        free_precon(s,p);
    }
    lis_matrix_destroy(A);
}

/* rate 1 keeps at most floor(nnz/(2n)) entries per row in L and in U */
static void test_fill_cap(void)
{
    LIS_MATRIX A = NULL;
    LIS_SOLVER s = NULL;
    LIS_PRECON p = NULL;
    LIS_INT i,lfil,most = 0;
    if(build_matrix(144,0,0,LIS_MATRIX_CSR,&A)) { CHECK(0,"matrix build"); return; }
    lfil = (LIS_INT)((double)A->nnz/(2.0*144.0));
    if(make_precon(A,"-p ilut -iluc_drop 0 -iluc_rate 1 -scale none",&s,&p)==LIS_SUCCESS)
    {
        for(i=0;i<p->L->n;i++)
        {
            CHECK(p->L->nnz[i]<=lfil && p->U->nnz[i]<=lfil,"row %d keeps %d in L and %d in U, cap %d",
                  (int)i,(int)p->L->nnz[i],(int)p->U->nnz[i],(int)lfil);
            if(p->L->nnz[i]>most) most = p->L->nnz[i];
        }
        if(nthreads()==1) CHECK(most==lfil,"the cap %d never binds (largest L row %d)",(int)lfil,(int)most);
        free_precon(s,p);
    }
    else CHECK(0,"fill cap: create failed");
    lis_matrix_destroy(A);
}

static void test_zero_pivot(const char *prec)
{
    LIS_MATRIX A = NULL,B = NULL;
    LIS_SOLVER s = NULL;
    LIS_PRECON p = NULL;
    LIS_INT ret,it;
    double e;
    char opt[160];
    if(build_matrix(2,3,0,LIS_MATRIX_CSR,&A)) { CHECK(0,"matrix build"); return; }
    snprintf(opt,sizeof(opt),"-p %s -scale none",prec);
    ret = make_precon(A,opt,&s,&p);
    CHECK(ret==LIS_BREAKDOWN,"%s: zero pivot gave %d, expected LIS_BREAKDOWN (%d)",prec,(int)ret,(int)LIS_BREAKDOWN);
    if(ret==LIS_SUCCESS) free_precon(s,p);

    snprintf(opt,sizeof(opt),"-i bicgstab -p %s -scale none",prec);
    ret = solve(A,2,opt,&it,&e,NULL);
    CHECK(ret!=LIS_SUCCESS,"%s: lis_solve accepted a zero pivot",prec);

    snprintf(opt,sizeof(opt),"-p %s -scale none -ilu_pivot_tol 1e-8",prec);
    ret = make_precon(A,opt,&s,&p);
    CHECK(ret==LIS_SUCCESS,"%s: regularized zero pivot gave %d",prec,(int)ret);
    if(ret==LIS_SUCCESS) free_precon(s,p);
    lis_matrix_destroy(A);

    /* the reciprocal of a denormal overflows */
    if(sizeof(LIS_SCALAR)==sizeof(double))
    {
        if(lis_matrix_create(LIS_COMM_WORLD,&B)==LIS_SUCCESS && lis_matrix_set_size(B,0,1)==LIS_SUCCESS &&
           lis_matrix_set_value(LIS_INS_VALUE,0,0,1e-310,B)==LIS_SUCCESS &&
           lis_matrix_set_type(B,LIS_MATRIX_CSR)==LIS_SUCCESS && lis_matrix_assemble(B)==LIS_SUCCESS)
        {
            snprintf(opt,sizeof(opt),"-p %s -scale none",prec);
            ret = make_precon(B,opt,&s,&p);
            CHECK(ret==LIS_BREAKDOWN,"%s: overflowing reciprocal gave %d, expected LIS_BREAKDOWN",prec,(int)ret);
            if(ret==LIS_SUCCESS) free_precon(s,p);
        }
        else CHECK(0,"denormal matrix build");
        if(B) lis_matrix_destroy(B);
    }
}

static void test_tiny(const char *prec)
{
    static const LIS_INT sizes[] = {1,2,3,5,9};
    int k;
    char opt[160];
    for(k=0;k<5;k++)
    {
        LIS_MATRIX A = NULL;
        LIS_INT it,ret;
        double e;
        if(build_matrix(sizes[k],1,0,LIS_MATRIX_CSR,&A)) { CHECK(0,"matrix build"); continue; }
        snprintf(opt,sizeof(opt),"-i bicgstab -p %s -tol 1e-14 -maxiter 100 -scale none",prec);
        ret = solve(A,sizes[k],opt,&it,&e,NULL);
        CHECK(ret==LIS_SUCCESS && e<1e-10,"%s, n=%d: ret=%d error=%g",prec,(int)sizes[k],(int)ret,e);
        lis_matrix_destroy(A);
    }
}

/* two runs agree bit for bit, and with one thread ilut-ras equals ilut */
static void test_repeat(void)
{
    LIS_MATRIX A = NULL;
    static double x1[576],x2[576],x3[576];
    LIS_INT i,i1,i2,i3,r1,r2,r3,same12 = 1,same13 = 1;
    double e;
    if(build_matrix(576,0,0,LIS_MATRIX_CSR,&A)) { CHECK(0,"matrix build"); return; }
    r1 = solve(A,576,"-i bicgstab -p ilut-ras -tol 1e-12 -maxiter 500 -scale none",&i1,&e,x1);
    r2 = solve(A,576,"-i bicgstab -p ilut-ras -tol 1e-12 -maxiter 500 -scale none",&i2,&e,x2);
    r3 = solve(A,576,"-i bicgstab -p ilut -tol 1e-12 -maxiter 500 -scale none",&i3,&e,x3);
    CHECK(r1==LIS_SUCCESS && r2==LIS_SUCCESS && r3==LIS_SUCCESS,"solve failed");
    for(i=0;i<576;i++)
    {
        if(x1[i]!=x2[i]) same12 = 0;
        if(x1[i]!=x3[i]) same13 = 0;
    }
    CHECK(i1==i2 && same12,"ilut-ras: two runs differ (%d and %d iterations)",(int)i1,(int)i2);
    if(nthreads()==1) CHECK(i1==i3 && same13,"ilut-ras (%d it) and ilut (%d it) differ",(int)i1,(int)i3);
    lis_matrix_destroy(A);
}

#ifdef USE_QUAD_PRECISION
static void test_quad(const char *prec)
{
    LIS_MATRIX A = NULL;
    LIS_INT it,ret;
    double e;
    char opt[160];
    if(build_matrix(400,0,0,LIS_MATRIX_CSR,&A)) { CHECK(0,"matrix build"); return; }
    snprintf(opt,sizeof(opt),"-i bicg -p %s -f quad -tol 1e-12 -maxiter 500 -scale none",prec);
    ret = solve(A,400,opt,&it,&e,NULL);
    CHECK(ret==LIS_SUCCESS && e<1e-8,"%s, quad precision: ret=%d error=%g",prec,(int)ret,e);
    lis_matrix_destroy(A);
}
#endif

/* Independent exact block solves with nonsymmetric, nonuniform scaling,
 * column pivoting and all explicit switches. No off-block entries. */
static void test_explicit_switches(void)
{
    static const double mat[4][4]={{1,6,0,0},{2,8,1,0},{0,1,5,1},{0,0,2,4}};
    static const char *profiles[]={
        "-ilut_rcm 1",
        "-ilut_row_scale 1",
        "-ilut_equil 1",
        "-ilutp 1 -ilutp_threshold 1",
        "-ilut_rcm 1 -ilut_row_scale 1",
        "-ilut_row_scale 1 -ilut_equil 1 -ilutp 1 -ilutp_threshold 1",
        "-ilut_rcm 1 -ilut_row_scale 1 -ilut_equil 1 -ilutp 1 -ilutp_threshold 1"
    };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,bt=NULL,x=NULL,h=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON p=NULL;
    LIS_INT i,j,d,n,nb;
    int cfg=-1,k,ok=1;
    char opt[256];
    double truth[8],aij;
#ifdef _OPENMP
    int previous=omp_get_max_threads(),dynamic=omp_get_dynamic();
    int workers[]={1,3,4};
    omp_set_dynamic(0);omp_set_num_threads(2);
#endif
    nb=nthreads();n=4*nb;
    if(nb>2 || lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_matrix_set_size(A,0,n)) {ok=0;goto done;}
    for(i=0;i<n;i++) truth[i]=1.0+0.19*i;
    for(d=0;d<nb;d++) for(i=0;i<4;i++) for(j=0;j<4;j++) {
        aij=mat[i][j]*(1.0+3*i)*(1.0+2*j);
        if(aij!=0.0 && lis_matrix_set_value(LIS_INS_VALUE,4*d+i,4*d+j,aij,A)) {ok=0;goto done;}
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&bt) ||
       lis_vector_duplicate(A,&x) || lis_vector_duplicate(A,&h)) {ok=0;goto done;}
    for(i=0;i<n;i++) {
        b->value[i]=bt->value[i]=0.0;
        d=i/4;
        for(j=0;j<4;j++) {
            b->value[i]+=mat[i%4][j]*(1.0+3*(i%4))*(1.0+2*j)*truth[4*d+j];
            bt->value[i]+=mat[j][i%4]*(1.0+3*j)*(1.0+2*(i%4))*truth[4*d+j];
        }
    }
    for(cfg=0;cfg<(int)(sizeof(profiles)/sizeof(profiles[0]));cfg++) {
#ifdef _OPENMP
        omp_set_num_threads(2);
#endif
        snprintf(opt,sizeof(opt),"-p ilut -scale none -ilut_drop 0 -ilut_rate 100 %s",profiles[cfg]);
        if(make_precon(A,opt,&s,&p) || !p->bptr || !p->ilut_perm || !p->ilut_row_scale ||
           p->L->factor_blocks!=nb || p->U->factor_blocks!=nb) {ok=0;goto done;}
        if(cfg==3 && (!p->ilutp_colperm || p->ilutp_swap_count<=0)) {ok=0;goto done;}
        for(k=0;k<3;k++) {
#ifdef _OPENMP
            omp_set_num_threads(workers[k]);
#endif
            if(lis_psolve(s,b,x) || lis_psolveh(s,bt,h)) {ok=0;goto done;}
            for(i=0;i<n;i++) if(!(fabs(x->value[i]-truth[i])<=1e-10) ||
                                !(fabs(h->value[i]-truth[i])<=1e-10)) {ok=0;goto done;}
        }
        free_precon(s,p);s=NULL;p=NULL;
    }
done:
    if(!ok) fprintf(stderr,"ILUT explicit switch failure: profile %d\n",cfg);
#ifdef _OPENMP
    omp_set_num_threads(previous);omp_set_dynamic(dynamic);
#endif
    free_precon(s,p);lis_vector_destroy(b);lis_vector_destroy(bt);
    lis_vector_destroy(x);lis_vector_destroy(h);lis_matrix_destroy(A);
    CHECK(ok,"ILUT explicit switch exact forward/adjoint regression");
    if(ok) puts("ILUT explicit switches: seven profiles, setup blocks and changed worker counts PASS");
}

int main(int argc,char **argv)
{
    static const char *precs[] = {"ilut","ilut-ras"};
    int k;
    if(lis_initialize(&argc,&argv)) return 1;
    test_defaults();
    for(k=0;k<2;k++)
    {
        test_converge(precs[k]);
        test_formats(precs[k]);
        test_exact_apply(precs[k]);
        test_adjoint(precs[k]);
#ifdef _OPENMP
        test_logical_blocks(precs[k],LIS_PRECISION_DEFAULT);
#ifdef USE_QUAD_PRECISION
        test_logical_blocks(precs[k],LIS_PRECISION_QUAD);
#endif
#endif
        test_zero_pivot(precs[k]);
        test_duplicate_entry(precs[k]);
        test_tiny(precs[k]);
#ifdef USE_QUAD_PRECISION
        test_quad(precs[k]);
#endif
    }
    test_explicit_switches();
#ifdef _OPENMP
    test_logical_blocks("ilut -ilut_rcm 1",LIS_PRECISION_DEFAULT);
    test_logical_blocks("ilut -ilut_rcm 1 -ilut_row_scale 1 -ilut_equil 1 -ilutp 1",LIS_PRECISION_DEFAULT);
#ifdef USE_QUAD_PRECISION
    test_logical_blocks("ilut -ilut_rcm 1",LIS_PRECISION_QUAD);
#endif
#endif
    test_structure(1);
    test_structure(4);
    test_fill_cap();
    test_repeat();
    lis_finalize();
    if(failures) fprintf(stderr,"testilutras: %d failed\n",failures);
    return failures ? 1 : 0;
}

#endif
