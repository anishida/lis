/* Smoothed-aggregation MFAMG: convergence, symmetry of the cycle, dependent
 * modes, isolated rows, numeric change, numeric refresh and refusals. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lislib.h"
#include "lis_adaptive.h"
#include "lis_nullspace_candidates.h"
#include "lis_solver_options.h"
#include "../src/precon/lis_mfamg_sa.h"

#if defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE) || defined(_LONG__LONG)
int main(void) { puts("SKIP: real FP64 with 32-bit indices only");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)

/* Three unknowns per node of an m^3 grid, nearest neighbours, weak coupling
 * inside a node. With isolated set, the first node is decoupled. */
static LIS_MATRIX grid(int m,int isolated,double indefinite)
{
    LIS_MATRIX A;
    int n=3*m*m*m,i,j,k,c,d;
    lis_matrix_create(LIS_COMM_WORLD,&A);lis_matrix_set_size(A,0,n);
    for(k=0;k<m;++k) for(j=0;j<m;++j) for(i=0;i<m;++i) for(c=0;c<3;++c) {
        int node=(k*m+j)*m+i,row=3*node+c;
        int nb[6]={i>0?node-1:-1,i<m-1?node+1:-1,j>0?node-m:-1,j<m-1?node+m:-1,
                   k>0?node-m*m:-1,k<m-1?node+m*m:-1};
        double diag=.01;
        for(d=0;d<6;++d) if(nb[d]>=0) {
            if(!(isolated && (!node || !nb[d]))) lis_matrix_set_value(LIS_INS_VALUE,row,3*nb[d]+c,-1.0,A);
            diag+=1;
        }
        for(d=0;d<3;++d) if(d!=c && !(isolated && !node)) lis_matrix_set_value(LIS_INS_VALUE,row,3*node+d,.002,A);
        lis_matrix_set_value(LIS_INS_VALUE,row,row,diag-indefinite,A);
    }
    lis_matrix_set_type(A,LIS_MATRIX_CSR);lis_matrix_assemble(A);
    return A;
}

static int run(int m,int modes,int isolated,int degree,int block,int limit)
{
    LIS_MATRIX A=grid(m,isolated,0);
    LIS_VECTOR b=NULL,x=NULL,u=NULL,v=NULL,z[4]={NULL};
    LIS_SOLVER s=NULL;
    LIS_INT iter,status;
    LIS_REAL mu,mv,nu;
    char options[200];
    int i,q,step,ok=0,n=A->n;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    CHECK(!lis_vector_duplicate(A,&u) && !lis_vector_duplicate(A,&v));
    for(q=0;q<modes;++q) {
        CHECK(!lis_vector_duplicate(A,&z[q]));
        /* mode 3 repeats mode 0 on most of the grid, so it is dependent in
         * nearly every aggregate */
        for(i=0;i<n;++i) z[q]->value[i]=q==3?(i%3==0)*(i<n/8?2.:1.):modes==1?1.:(i%3==q);
    }
    CHECK(!lis_solver_create(&s));
    snprintf(options,sizeof(options),"-i cg -p mfamg -mfamg_block_size %d -mfamg_smoothed_aggregation %d "
             "-mfamg_sa_fp32 0 -tol 1e-10 -maxiter 300",block,degree);
    CHECK(!lis_solver_set_option(options,s));
    CHECK(!lis_solver_set_near_nullspace(s,modes,z));
    for(step=0;step<2;++step) {
        double r=0,bn=0;
        if(step) { /* new values, same structure */
            for(i=0;i<A->nnz;++i) A->value[i]*=3.;
            for(i=0;i<n;++i) for(q=A->ptr[i];q<A->ptr[i+1];++q) if(A->index[q]==i) A->value[q]+=.5;
            CHECK(!lis_matrix_mark_values_changed(A));
        }
        for(i=0;i<n;++i) b->value[i]=1.+(i*7)%5;
        lis_vector_set_all(0.,x);
        CHECK(!lis_solve(A,b,x,s));
        lis_solver_get_iter(s,&iter);lis_solver_get_status(s,&status);
        CHECK(status==0 && iter<=limit);
        for(i=0;i<n;++i) {
            double t=b->value[i];
            for(q=A->ptr[i];q<A->ptr[i+1];++q) t-=A->value[q]*x->value[A->index[q]];
            r=hypot(r,t);bn=hypot(bn,b->value[i]);
        }
        CHECK(r<=1e-9*bn);
    }
    printf("grid %d modes=%d isolated=%d degree=%d block=%d: %d iterations\n",m,modes,isolated,degree,block,(int)iter);
    /* symmetric and positive: (M u,v) = (u,M v), (M u,u) > 0; in place too */
    {
        LIS_PRECON pc=NULL;
        LIS_VECTOR Mu=NULL,Mv=NULL;
        CHECK(!lis_precon_create(s,&pc));
        s->precon=pc;
        CHECK(!lis_vector_duplicate(A,&Mu) && !lis_vector_duplicate(A,&Mv));
        for(i=0;i<n;++i) { u->value[i]=(i*31)%17-8;v->value[i]=(i*13)%11-5; }
        CHECK(!lis_psolve(s,u,Mu) && !lis_psolve(s,v,Mv));
        lis_vector_nrm2(Mu,&nu);
        for(mu=mv=0,i=0;i<n;++i) { mu+=Mu->value[i]*v->value[i];mv+=u->value[i]*Mv->value[i]; }
        CHECK(fabs(mu-mv)<=1e-9*nu*n);
        for(mu=0,i=0;i<n;++i) mu+=Mu->value[i]*u->value[i];
        CHECK(mu>0);
        CHECK(!lis_psolve(s,u,u));
        for(i=0;i<n;++i) CHECK(fabs(u->value[i]-Mu->value[i])<=1e-12*nu);
        s->precon=NULL;
        lis_precon_destroy(pc);lis_vector_destroy(Mu);lis_vector_destroy(Mv);
    }
    ok=1;
done:
    for(q=0;q<4;++q) if(z[q]) lis_vector_destroy(z[q]);
    if(s) lis_solver_destroy(s);
    lis_vector_destroy(b);lis_vector_destroy(x);lis_vector_destroy(u);lis_vector_destroy(v);
    lis_matrix_destroy(A);
    return ok;
}

/* Largest difference of two cycles on one vector, relative to the result. */
static double cycle_gap(LIS_SOLVER s,LIS_PRECON p,LIS_PRECON q,LIS_MATRIX A)
{
    LIS_VECTOR r=NULL,x=NULL,y=NULL;
    LIS_PRECON saved=s->precon;
    double gap=HUGE_VAL,top=0;
    int i,ok;
    ok=!lis_vector_duplicate(A,&r) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&y);
    if(ok) {
        for(i=0;i<A->n;++i) r->value[i]=(i*31)%17-8;
        s->precon=p;ok=!lis_psolve(s,r,x);
        s->precon=q;ok=ok && !lis_psolve(s,r,y);
    }
    if(ok) for(gap=0,i=0;i<A->n;++i) {
        if(fabs(y->value[i])>top) top=fabs(y->value[i]);
        if(!(fabs(x->value[i]-y->value[i])<=gap)) gap=fabs(x->value[i]-y->value[i]);
    }
    s->precon=saved;
    if(r) lis_vector_destroy(r);
    if(x) lis_vector_destroy(x);
    if(y) lis_vector_destroy(y);
    return gap/(top>0?top:1);
}

/* The hierarchy of a sequence follows new values. Back at values it was built
 * for it must equal a new setup, whatever came between. (After other changes a
 * new setup may break ties between equal couplings differently.) It is
 * rebuilt after a contact closes and after a change of its other input. */
static int refresh(int modes,int isolated,int block,int map)
{
    enum { M=12 };
    LIS_MATRIX A=grid(M,isolated,0),F=NULL;
    LIS_VECTOR b=NULL,x=NULL,z[4]={NULL};
    LIS_SOLVER s=NULL;
    LIS_PRECON fresh=NULL;
    LIS_INT status,*node=NULL;
    char options[200];
    double *start=malloc(A->nnz*sizeof(double)),gap;
    int i,q,step,ok=0,n=A->n;
    CHECK(start);
    memcpy(start,A->value,A->nnz*sizeof(double));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    for(q=0;q<modes;++q) {
        CHECK(!lis_vector_duplicate(A,&z[q]));
        for(i=0;i<n;++i) z[q]->value[i]=q==3?(i%3==0)*(i<n/8?2.:1.):modes==1?1.:(i%3==q);
    }
    CHECK(!lis_solver_create(&s));
    CHECK(lis_solver_set_option("-mfamg_sa_refresh 3",s));
    snprintf(options,sizeof(options),"-i cg -p mfamg -mfamg_block_size %d -mfamg_smoothed_aggregation 2 -mfamg_sa_fp32 0 "
             "-tol 1e-10 -maxiter 300",block);
    CHECK(!lis_solver_set_option(options,s));
    CHECK(!lis_solver_set_near_nullspace(s,modes,z));
    if(map) { /* nodes numbered backwards, every fifth split into single unknowns */
        CHECK(node=malloc(n*sizeof(*node)));
        for(i=0;i<n;++i) node[i]=i/3%5?n-i/3:-1;
        CHECK(!lis_solver_set_mfamg_node_map(s,n,node));
    }
    for(i=0;i<n;++i) b->value[i]=1.+(i*7)%5;
    for(step=0;step<7;++step) {
        int expect=step==1?1:step==2?2:step==4?1:0;
        for(i=0;i<A->nnz;++i) A->value[i]=start[i]*(step==1?3.:step>=4?4.:1.);
        for(i=0;i<n;++i) for(q=A->ptr[i];q<A->ptr[i+1];++q) if(A->index[q]==i) {
            if(step==1) A->value[q]+=.1*(1+i%2);
            if(step>=3 && i>n-60) A->value[q]*=1048576.;  /* a contact closes and stays */
        }
        if(step==5) {                                /* another basis */
            for(i=0;i<n;++i) z[0]->value[i]*=1+i%2;
            CHECK(!lis_solver_set_near_nullspace(s,modes,z));
        }
        if(step==6) CHECK(!lis_solver_set_option("-mfamg_sa_refresh 0",s));
        CHECK(!lis_matrix_mark_values_changed(A));
        lis_vector_set_all(0.,x);
        CHECK(!lis_solve_sequence(A,b,x,s));
        lis_solver_get_status(s,&status);
        CHECK(status==0);
        CHECK(lis_precon_mfamg_sa_refreshes(s->sequence_precon)==expect);
        CHECK(!lis_precon_create(s,&fresh));
        gap=cycle_gap(s,s->sequence_precon,fresh,A);
        lis_precon_destroy(fresh);fresh=NULL;
        /* the unit row of a dependent mode does not scale with the matrix */
        /* a refresh estimates the spectrum with fewer steps than a setup */
        CHECK(gap<=(step==1 || (step==4 && modes==4)?.2:expect?.02:1e-9));
    }
    CHECK(!lis_solver_set_option("-mfamg_sa_refresh 1",s));
    if(isolated) { /* the full grid does not fit into the pattern */
        F=grid(M,0,0);
        lis_vector_set_all(0.,x);
        CHECK(!lis_solve_sequence(A,b,x,s));
        s->A=F;
        CHECK(!lis_precon_psd_update(s,s->sequence_precon));
        CHECK(lis_precon_mfamg_sa_refreshes(s->sequence_precon)==0);
        CHECK(!lis_precon_create(s,&fresh));
        gap=cycle_gap(s,s->sequence_precon,fresh,F);
        s->A=A;
        CHECK(gap<=1e-9);
    } else {       /* not positive definite, then usable again */
        for(i=0;i<A->nnz;++i) A->value[i]=-start[i];
        CHECK(!lis_matrix_mark_values_changed(A));
        CHECK(lis_solve_sequence(A,b,x,s)==LIS_BREAKDOWN);
        memcpy(A->value,start,A->nnz*sizeof(double));
        CHECK(!lis_matrix_mark_values_changed(A));
        lis_vector_set_all(0.,x);
        CHECK(!lis_solve_sequence(A,b,x,s));
        lis_solver_get_status(s,&status);
        CHECK(status==0);
    }
    printf("refresh modes=%d isolated=%d block=%d map=%d\n",modes,isolated,block,map);
    ok=1;
done:
    if(fresh) lis_precon_destroy(fresh);
    if(s) lis_solver_destroy(s);
    for(q=0;q<4;++q) if(z[q]) lis_vector_destroy(z[q]);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    if(F) lis_matrix_destroy(F);
    lis_matrix_destroy(A);
    free(node);free(start);
    return ok;
}

static int refusals(void)
{
    LIS_MATRIX A=grid(9,0,20.); /* negative definite */
    LIS_VECTOR b=NULL,x=NULL,z[1]={NULL};
    LIS_SOLVER s=NULL;
    int ok=0;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&z[0]));
    lis_vector_set_all(1.,b);lis_vector_set_all(1.,z[0]);lis_vector_set_all(0.,x);
    CHECK(!lis_solver_create(&s));
    CHECK(lis_solver_set_option("-mfamg_smoothed_aggregation 5",s));
    CHECK(lis_solver_set_option("-mfamg_smoothed_aggregation x",s));
    CHECK(!lis_solver_set_option("-i cg -p mfamg -mfamg_smoothed_aggregation 2",s));
    CHECK(!lis_solver_set_near_nullspace(s,1,z));
    CHECK(lis_solve(A,b,x,s)==LIS_BREAKDOWN);
    ok=1;
done:
    if(s) lis_solver_destroy(s);
    lis_vector_destroy(b);lis_vector_destroy(x);lis_vector_destroy(z[0]);
    lis_matrix_destroy(A);
    return ok;
}

/* Nodes with one, two or no removed unknowns, in several equation orders.
 * With the node map the iteration count must stay near that of the full grid.
 * mode 0 passes the map directly, mode 1 lets the rigid body helper set it and
 * takes the options from the FEA profile. */
static int uneven(int order,int mode)
{
    enum { M=12 };
    LIS_MATRIX F=grid(M,0,0),A=NULL;
    LIS_VECTOR b=NULL,x=NULL,z[3]={NULL};
    LIS_SOLVER s=NULL;
    LIS_INT iter,status,*node=NULL,*axis=NULL;
    int32_t *cls=NULL;
    int64_t *eq=NULL;
    double *xyz=NULL,r=0,bn=0;
    int *to=malloc(F->n*sizeof(int)),*from=malloc(F->n*sizeof(int)),i,j,n=0,pass,ok=0;
    CHECK(to && from);
    for(pass=0;pass<(order==1?3:1);++pass) for(i=0;i<F->n;++i) {
        int nd=i/3,c=i%3;
        if(order==1 && c!=pass) continue;       /* all x, then all y, then all z */
        if((nd%7==0 && c==0) || (nd%11==0 && c!=1)) { to[i]=-1;continue; }
        to[i]=n;from[n++]=i;
    }
    if(order==2) for(i=n-1;i>0;--i) {           /* shuffled */
        j=(int)((i*7919L+13)%(i+1));
        { int t=from[i];from[i]=from[j];from[j]=t; }
    }
    for(i=0;i<n;++i) to[from[i]]=i;
    node=malloc(n*sizeof(*node));axis=malloc(n*sizeof(*axis));
    cls=malloc(n*sizeof(*cls));eq=malloc(n*sizeof(*eq));xyz=malloc(3*sizeof(double)*M*M*M);
    CHECK(node && axis && cls && eq && xyz);
    lis_matrix_create(LIS_COMM_WORLD,&A);lis_matrix_set_size(A,0,n);
    for(i=0;i<n;++i) {
        node[i]=5000-from[i]/3;axis[i]=from[i]%3;eq[i]=from[i]/3;cls[i]=(int32_t)axis[i];
        for(j=F->ptr[from[i]];j<F->ptr[from[i]+1];++j) if(to[F->index[j]]>=0)
            lis_matrix_set_value(LIS_INS_VALUE,i,to[F->index[j]],F->value[j],A);
    }
    for(i=0;i<M*M*M;++i) { xyz[3*i]=i%M;xyz[3*i+1]=i/M%M;xyz[3*i+2]=i/M/M; }
    lis_matrix_set_type(A,LIS_MATRIX_CSR);CHECK(!lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i cg -p mfamg -mfamg_smoothed_aggregation 2 -tol 1e-10 -maxiter 300",s));
    if(mode) {
        LIS_FEA_PROFILE_INPUT in={0};
        LIS_FEA_PROFILE_DECISION out;
        in.struct_size=sizeof(in);in.requested=LIS_FEA_PROFILE_AUTO_V3;
        in.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;in.contact=LIS_FEA_CONTACT_NONE;
        in.n=n;in.basis_count=6;in.symmetric_psd=1;in.cpu_serial_fp64_csr=1;
        CHECK(!lis_fea_select_profile(&in,&out));
#ifdef USE_MPI  /* never selected in this build */
        CHECK(out.options==NULL);
#else
        CHECK(out.profile==LIS_FEA_PROFILE_MFAMG_SA);
        CHECK(!lis_solver_set_option_replace(out.options,s));
        CHECK(!lis_solver_set_option("-tol 1e-10 -maxiter 300",s));
#endif
        CHECK(!lis_solver_prepare_amg_rigid_body_basis(A,s,M*M*M,xyz,eq,cls,NULL,1e-8,NULL));
        CHECK(s->mfamg_node_map_n==n && s->mfamg_node_map_block==3);
    } else {
        for(j=0;j<3;++j) {
            CHECK(!lis_vector_duplicate(A,&z[j]));
            for(i=0;i<n;++i) z[j]->value[i]=axis[i]==j;
        }
        CHECK(!lis_solver_set_near_nullspace(s,3,z));
        CHECK(!lis_solver_set_mfamg_node_map(s,n,node));
    }
    for(i=0;i<n;++i) b->value[i]=1.+(i*7)%5;
    lis_vector_set_all(0.,x);
    CHECK(!lis_solve(A,b,x,s));
    lis_solver_get_iter(s,&iter);lis_solver_get_status(s,&status);
    printf("uneven nodes order=%d mode=%d n=%d: %d iterations\n",order,mode,n,(int)iter);
    CHECK(status==0 && iter<=24);
    for(i=0;i<n;++i) {
        double t=b->value[i];
        for(j=A->ptr[i];j<A->ptr[i+1];++j) t-=A->value[j]*x->value[A->index[j]];
        r=hypot(r,t);bn=hypot(bn,b->value[i]);
    }
    CHECK(r<=1e-9*bn);
    CHECK(lis_solver_set_mfamg_node_map(s,3,NULL)==LIS_ERR_ILL_ARG);
    CHECK(lis_solver_set_mfamg_node_map(s,0,node)==LIS_ERR_ILL_ARG);
    CHECK(!lis_solver_set_mfamg_node_map(s,0,NULL) && s->mfamg_node_map==NULL);
    ok=1;
done:
    for(j=0;j<3;++j) if(z[j]) lis_vector_destroy(z[j]);
    if(s) lis_solver_destroy(s);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    if(A) lis_matrix_destroy(A);
    lis_matrix_destroy(F);
    free(to);free(from);free(node);free(axis);free(cls);free(eq);free(xyz);
    return ok;
}

/* The cycle in binary32 stays close to that in FP64 and costs no iterations
 * beyond rounding, also after a refresh. Values outside the range of binary32
 * keep the FP64 cycle; a change of the option takes effect in a sequence. */
static int single(void)
{
    enum { M=14 };
    static const double scale[]={1,4,0x1p40,0x1p-40,0x1p116};  /* exact, no new ties */
    LIS_MATRIX A=grid(M,0,0);
    LIS_VECTOR b=NULL,x=NULL,z[3]={NULL};
    LIS_SOLVER s=NULL;
    LIS_PRECON fresh=NULL;
    LIS_INT iter,status,first;
    double *start=malloc(A->nnz*sizeof(double)),gap;
    int i,q,step,ok=0,n=A->n;
    CHECK(start);
    memcpy(start,A->value,A->nnz*sizeof(double));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    CHECK(!lis_solver_create(&s));
    CHECK(lis_solver_set_option("-mfamg_sa_fp32 2",s));
    CHECK(!lis_solver_set_option("-i cg -p mfamg -mfamg_block_size 3 -mfamg_smoothed_aggregation 2 "
                                 "-tol 1e-10 -maxiter 300",s));
    for(q=0;q<3;++q) {
        CHECK(!lis_vector_duplicate(A,&z[q]));
        for(i=0;i<n;++i) z[q]->value[i]=i%3==q;
    }
    CHECK(!lis_solver_set_near_nullspace(s,3,z));
    for(i=0;i<n;++i) b->value[i]=1.+(i*7)%5;
    for(step=0;step<5;++step) {
        for(i=0;i<A->nnz;++i) A->value[i]=scale[step]*start[i];
        CHECK(!lis_matrix_mark_values_changed(A));
        CHECK(!lis_solver_set_option("-mfamg_sa_fp32 0",s));
        lis_vector_set_all(0.,x);CHECK(!lis_solve(A,b,x,s));
        lis_solver_get_iter(s,&first);
        CHECK(!lis_precon_create(s,&fresh));                    /* FP64 */
        CHECK(!lis_solver_set_option("-mfamg_sa_fp32 -1",s));
        if(step==4) CHECK(!lis_solver_set_option("-mfamg_sa_refresh 0",s));
        lis_vector_set_all(0.,x);CHECK(!lis_solve_sequence(A,b,x,s));
        lis_solver_get_iter(s,&iter);lis_solver_get_status(s,&status);
        CHECK(status==0 && iter<=first+1);
        CHECK(lis_precon_mfamg_sa_refreshes(s->sequence_precon)==step%4);
        gap=cycle_gap(s,s->sequence_precon,fresh,A);
        printf("binary32 cycle, scale %g: %d iterations, FP64 %d, gap %.1e\n",
            scale[step],(int)iter,(int)first,gap);
        CHECK(gap<=(step%4?.02:1e-4) && (step==4?gap<=1e-12:gap>1e-12));
        lis_precon_destroy(fresh);fresh=NULL;
    }
    /* the matrix is unchanged, only the option */
    memcpy(A->value,start,A->nnz*sizeof(double));
    CHECK(!lis_matrix_mark_values_changed(A));
    lis_vector_set_all(0.,x);CHECK(!lis_solve_sequence(A,b,x,s));
    CHECK(!lis_solver_set_option("-mfamg_sa_fp32 0",s));
    lis_vector_set_all(0.,x);CHECK(!lis_solve_sequence(A,b,x,s));
    CHECK(!lis_precon_create(s,&fresh));
    CHECK(cycle_gap(s,s->sequence_precon,fresh,A)<=1e-12);
    ok=1;
done:
    if(fresh) lis_precon_destroy(fresh);
    for(q=0;q<3;++q) if(z[q]) lis_vector_destroy(z[q]);
    if(s) lis_solver_destroy(s);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    lis_matrix_destroy(A);free(start);
    return ok;
}

/* Penalty contact without friction: every node of one layer is tied along an
 * inclined normal to four nodes of the next. Closes, stiffens and opens within
 * one pattern. With map, some unknowns are removed and nodes are labelled. */
static int contact(int map,int refresh)
{
    enum { M=12 };
    static const double stiff[]={0,1e2,1e4,1e6,0},weight[5]={1,-.3,-.3,-.2,-.2},normal[3]={.36,.48,.8};
    LIS_MATRIX F=grid(M,0,0),A=NULL;
    LIS_VECTOR b=NULL,x=NULL,z[3]={NULL};
    LIS_SOLVER s=NULL;
    LIS_PRECON fresh=NULL;
    LIS_INT iter,status,*node=NULL;
    double *base=NULL,*spring=NULL;
    int *to=malloc(F->n*sizeof(int)),i,j,p,q,c,d,step,n=0,ok=0;
    CHECK(to && (node=malloc(F->n*sizeof(*node))));
    for(i=0;i<F->n;++i) if(map && i/3%7==0 && i%3==1) to[i]=-1;else { node[n]=i/3;to[i]=n++; }
    lis_matrix_create(LIS_COMM_WORLD,&A);lis_matrix_set_size(A,0,n);
    /* the pattern, with values that never cancel; then the two parts */
    for(step=0;step<3;++step) {
        if(step) for(i=0;i<A->nnz;++i) A->value[i]=0;
#define ADD(r,c,v) do { int r_=to[r],c_=to[c]; if(r_>=0 && c_>=0) { \
        if(!step) lis_matrix_set_value(LIS_INS_VALUE,r_,c_,1.,A); \
        else { for(q=A->ptr[r_];A->index[q]!=c_;++q);A->value[q]+=(v); } } } while(0)
        if(step<2) for(i=0;i<F->n;++i) for(j=F->ptr[i];j<F->ptr[i+1];++j) ADD(i,F->index[j],F->value[j]);
        if(step!=1) for(i=0;i<M-1;++i) for(j=0;j<M-1;++j) {
            int e[5],l=M*M*(M/2);
            e[0]=l+i*M+j;e[1]=l-M*M+i*M+j;e[2]=e[1]+1;e[3]=e[1]+M;e[4]=e[3]+1;
            for(p=0;p<25;++p) for(c=0;c<3;++c) for(d=0;d<3;++d)
                ADD(3*e[p/5]+c,3*e[p%5]+d,weight[p/5]*weight[p%5]*normal[c]*normal[d]);
        }
#undef ADD
        if(!step) {
            lis_matrix_set_type(A,LIS_MATRIX_CSR);CHECK(!lis_matrix_assemble(A));
            CHECK((base=malloc(A->nnz*sizeof(double))) && (spring=malloc(A->nnz*sizeof(double))));
        } else memcpy(step==1?base:spring,A->value,A->nnz*sizeof(double));
    }
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i cg -p mfamg -mfamg_block_size 3 -mfamg_smoothed_aggregation 2 "
                                 "-tol 1e-8 -maxiter 300",s));
    for(q=0;q<3;++q) {
        CHECK(!lis_vector_duplicate(A,&z[q]));
        for(i=0;i<F->n;++i) if(to[i]>=0) z[q]->value[to[i]]=i%3==q;
    }
    if(refresh==2) CHECK(!lis_solver_set_option("-mfamg_sa_refresh 2",s));
    CHECK(!lis_solver_set_near_nullspace(s,3,z));
    if(map) CHECK(!lis_solver_set_mfamg_node_map(s,n,node));
    for(i=0;i<n;++i) b->value[i]=1.+(i*7)%5;
    for(step=0;step<5;++step) {
        double r=0,bn=0;
        for(i=0;i<A->nnz;++i) A->value[i]=base[i]+stiff[step]*spring[i];
        CHECK(!lis_matrix_mark_values_changed(A));
        lis_vector_set_all(0.,x);
        CHECK(!lis_solve_sequence(A,b,x,s));
        lis_solver_get_iter(s,&iter);lis_solver_get_status(s,&status);
        printf("contact map=%d refresh=%d stiffness=%g: %d iterations, local %d\n",map,refresh,stiff[step],(int)iter,
               (int)lis_precon_mfamg_sa_local_rows(s->sequence_precon));
        CHECK(status==0 && iter<=20);
        for(i=0;i<n;++i) {
            double t=b->value[i];
            for(q=A->ptr[i];q<A->ptr[i+1];++q) t-=A->value[q]*x->value[A->index[q]];
            r=hypot(r,t);bn=hypot(bn,b->value[i]);
        }
        CHECK(r<=1e-6*bn);
        CHECK(!lis_precon_create(s,&fresh));  /* refreshed or not, close to a new one */
        CHECK(cycle_gap(s,s->sequence_precon,fresh,A)<=.5);
        lis_precon_destroy(fresh);fresh=NULL;
    }
    ok=1;
done:
    if(fresh) lis_precon_destroy(fresh);
    if(s) lis_solver_destroy(s);
    for(q=0;q<3;++q) if(z[q]) lis_vector_destroy(z[q]);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    if(A) lis_matrix_destroy(A);
    lis_matrix_destroy(F);
    free(to);free(node);free(base);free(spring);
    return ok;
}

/* Thin plate clamped at one end. Keep the two-layer rigid mode tests and
 * exercise the shell basis with one HEX8 through the thickness. */
static int thin(double hz,int limit,int shell,const char *method)
{
    enum { NX=24,NY=12 };
    const int NZ=shell?1:2;
    const double h[3]={1,1,hz},gp=0.577350269189626;
    int nn=(NX+1)*(NY+1)*(NZ+1),n=3*nn,g,a,b,i,j,k,q,ok=0,step;
    double ke[24][24]={{0}},*full=calloc((size_t)n*81,sizeof(double));
    LIS_INT *ptr=NULL,*idx=NULL,nnz=0,iter,status;
    LIS_SCALAR *val=NULL;
    LIS_MATRIX A=NULL;
    LIS_VECTOR b1=NULL,x=NULL,z[6]={NULL};
    LIS_SOLVER s=NULL;
    double *xyz=NULL;
    int64_t *eq=NULL;
    int32_t *cls=NULL;
    LIS_INT *pair=NULL;
    CHECK(full!=NULL);
    for(g=0;g<8;++g) {              /* E=1, nu=0.3 */
        const double lame=0.3/(1.3*0.4),mu=1/2.6;
        double d[8][3],vol=h[0]*h[1]*h[2]/8;
        for(a=0;a<8;++a) for(i=0;i<3;++i) {
            d[a][i]=(a>>i&1?1:-1)/h[i]/4;
            for(j=0;j<3;++j) if(j!=i) d[a][i]*=1+(a>>j&1?1:-1)*(g>>j&1?gp:-gp);
        }
        for(a=0;a<8;++a) for(b=0;b<8;++b) for(i=0;i<3;++i) for(j=0;j<3;++j) {
            double v=lame*d[a][i]*d[b][j]+mu*d[a][j]*d[b][i];
            if(i==j) for(k=0;k<3;++k) v+=mu*d[a][k]*d[b][k];
            ke[3*a+i][3*b+j]+=v*vol;
        }
    }
#define NODE(i,j,k) ((i)*(NY+1)*(NZ+1)+(j)*(NZ+1)+(k))
    for(i=0;i<NX;++i) for(j=0;j<NY;++j) for(k=0;k<NZ;++k)   /* 27 neighbour slots */
        for(a=0;a<8;++a) for(b=0;b<8;++b) {
            int row=NODE(i+(a&1),j+(a>>1&1),k+(a>>2&1)),p,r;
            int slot=((b&1)-(a&1)+1)*9+((b>>1&1)-(a>>1&1)+1)*3+(b>>2&1)-(a>>2&1)+1;
            for(p=0;p<3;++p) for(r=0;r<3;++r) full[((size_t)row*3+p)*81+slot*3+r]+=ke[3*a+p][3*b+r];
        }
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,n));
    CHECK(!lis_matrix_malloc_csr(n,(LIS_INT)n*81,&ptr,&idx,&val));
    ptr[0]=0;
    for(i=0;i<=NX;++i) for(j=0;j<=NY;++j) for(k=0;k<=NZ;++k) for(a=0;a<3;++a) {
        int row=3*NODE(i,j,k)+a;
        for(q=0;q<27;++q) {
            int u=i+q/9-1,v=j+q/3%3-1,w=k+q%3-1;
            if(u<0 || u>NX || v<0 || v>NY || w<0 || w>NZ) continue;
            for(b=0;b<3;++b) {
                int col=3*NODE(u,v,w)+b;
                double t=full[(size_t)row*81+q*3+b];
                if(!i || !u) t=row==col;    /* clamped */
                if(t==0 && row!=col) continue;
                idx[nnz]=col;val[nnz++]=t;
            }
        }
        ptr[row+1]=nnz;
    }
    CHECK(!lis_matrix_set_csr(nnz,ptr,idx,val,A) && !lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b1) && !lis_vector_duplicate(A,&x));
    lis_vector_set_all(0.,b1);
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i cg -p mfamg -mfamg_block_size 3 -mfamg_smoothed_aggregation 2 "
                                 "-tol 1e-6 -maxiter 500 -projected_maxiter 0",s));
    if(!shell)for(q=0;q<6;++q) { CHECK(!lis_vector_duplicate(A,&z[q]));lis_vector_set_all(0.,z[q]); }
    for(i=0;i<=NX;++i) for(j=0;j<=NY;++j) for(k=0;k<=NZ;++k) {
        int row=3*NODE(i,j,k);
        double c[3]={i-NX/2.,j-NY/2.,(k-NZ/2.)*hz};
        for(q=0;q<3 && i && !shell;++q) {
            z[q]->value[row+q]=1;
            z[3+q]->value[row+(q+1)%3]=-c[(q+2)%3];z[3+q]->value[row+(q+2)%3]=c[(q+1)%3];
        }
        if(i) for(q=0;q<3;++q) b1->value[row+q]=q==2;
    }
    if(!shell)CHECK(!lis_solver_set_near_nullspace(s,6,z));
    else{
        /* Cyclic permutation of axes, translated origin, scaled normal. */
        const double normal[3]={5,0,0},zero[3]={0},origin[3]={2,-1,4};
        LIS_AMG_BASIS_DIAGNOSTICS diag;
        LIS_INT dim;
        xyz=malloc(3*nn*sizeof(*xyz));eq=malloc(n*sizeof(*eq));
        cls=malloc(n*sizeof(*cls));pair=malloc(n*sizeof(*pair));
        CHECK(xyz && eq && cls && pair);
        for(i=0;i<=NX;i++)for(j=0;j<=NY;j++)for(k=0;k<=NZ;k++){
            int node=NODE(i,j,k);
            xyz[3*node]=origin[0]+(k-.5)*hz;
            xyz[3*node+1]=origin[1]+i-NX*.5;
            xyz[3*node+2]=origin[2]+j-NY*.5;
            for(q=0;q<3;q++){
                int row=3*node+q;
                eq[row]=node;cls[row]=i?(q+1)%3:LIS_AMG_DOF_EXCLUDED;
                pair[row]=node/2;
            }
        }
        CHECK(!lis_solver_set_option("-mfamg_block_size 6",s));
        CHECK(!lis_solver_set_mfamg_node_map(s,n,pair));
        if(shell>=2){
            CHECK(!lis_solver_prepare_amg_rigid_body_basis(A,s,nn,xyz,eq,cls,origin,1e-10,&diag));
            CHECK(!lis_solver_set_mfamg_node_map(s,n,pair));
        }else{
            CHECK(!lis_solver_prepare_amg_shell_basis(A,s,nn,xyz,eq,cls,origin,normal,1e-10,&diag));
            CHECK(diag.input_count==9 && diag.accepted_count==9);
            CHECK(lis_solver_prepare_amg_shell_basis(A,s,nn,xyz,eq,cls,origin,zero,1e-10,NULL)==LIS_ERR_ILL_ARG);
            CHECK(lis_solver_prepare_amg_shell_basis(A,s,nn,xyz,eq,cls,origin,NULL,1e-10,NULL)==LIS_ERR_ILL_ARG);
            cls[n-1]=LIS_AMG_DOF_RX;
            CHECK(lis_solver_prepare_amg_shell_basis(A,s,nn,xyz,eq,cls,origin,normal,1e-10,NULL)==LIS_ERR_ILL_ARG);
            CHECK(!lis_solver_get_amg_coarse_basis_dim(s,&dim) && dim==9);
        }
        CHECK(s->mfamg_node_map_n==n && !memcmp(s->mfamg_node_map,pair,n*sizeof(*pair)));
    }
    if(method) CHECK(!lis_solver_set_option((char *)method,s));
    if(shell==4) {
        CHECK(!lis_solver_set_option("-i fgmres -restart 60",s));
        CHECK(!lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
        CHECK(!lis_solver_set_sequence_mfamg_adaptive(s,4,500));
#ifdef USE_MPI
        /* Adaptive AUTO is serial-only, even for a single MPI rank. */
        lis_vector_set_all(0.,x);
        CHECK(lis_solve_sequence(A,b1,x,s)==LIS_ERR_NOT_IMPLEMENTED);
        ok=1;
        goto done;
#endif
    }
    for(step=0;step<(shell==2 || shell==4?4:2);++step) {
        double r=0,bn=0;
        if(step==2)
            for(i=1;i<=NX;i++)for(j=0;j<=NY;j++)for(k=0;k<=NZ;k++)
                b1->value[3*NODE(i,j,k)+2]+=0.2*j/NY;
        lis_vector_set_all(0.,x);
        if(shell==3 && step){
            LIS_INT result;
            LIS_VECTOR *old=s->amg_coarse_basis;
            CHECK(lis_solve_sequence_mfamg_trial(A,b1,x,s,z[0],1e-6,-1,0,&result)==LIS_ERR_ILL_ARG);
            /* A numerical failure retries once, even if both solves fail. */
            CHECK(!lis_solver_set_option("-maxiter 1",s));
            CHECK(!lis_solve_sequence_mfamg_trial(A,b1,x,s,z[0],1e-6,0,0,&result));
            CHECK(result==LIS_MFAMG_TRIAL_RETRIED && s->retcode==LIS_MAXITER);
            CHECK(s->amg_coarse_basis==old && s->amg_coarse_basis_dim==6);
            CHECK(s->sequence_diag_initial_residual==s->sequence_diag_rhs_norm);
            CHECK(!lis_solver_set_option("-maxiter 500",s));
            lis_vector_set_all(0.,x);
            CHECK(!lis_solve_sequence_mfamg_trial(A,b1,x,s,z[0],1e-6,1,0,&result));
            CHECK(result==LIS_MFAMG_TRIAL_RESTORED && s->retcode==LIS_SUCCESS);
            CHECK(s->amg_coarse_basis==old && !s->sequence_precon);
            CHECK(s->sequence_true_residual_valid && s->sequence_true_relative_residual<=1e-6);
            lis_vector_set_all(0.,x);
            CHECK(!lis_solve_sequence_mfamg_trial(A,b1,x,s,z[0],1e-6,limit,0,&result));
            CHECK(result==LIS_MFAMG_TRIAL_ACCEPTED && s->amg_coarse_basis_dim==7);
            lis_vector_set_all(0.,x);
            CHECK(!lis_solve_sequence_mfamg_trial(A,b1,x,s,z[0],1e-6,limit,0,&result));
            CHECK(result==LIS_MFAMG_TRIAL_SKIPPED && s->amg_coarse_basis_dim==7);
        }else CHECK(!lis_solve_sequence(A,b1,x,s));
        if(shell==3 && !step){
            CHECK(!lis_vector_duplicate(A,&z[0]));
            CHECK(!lis_vector_copy(x,z[0]));
        }
        lis_solver_get_iter(s,&iter);lis_solver_get_status(s,&status);
        printf("thin hz=%g step=%d: %d iterations\n",hz,step,(int)iter);
        CHECK(status==0 && iter<=limit);
        for(i=0;i<n;++i) {
            double t=b1->value[i];
            for(q=A->ptr[i];q<A->ptr[i+1];++q) t-=A->value[q]*x->value[A->index[q]];
            r=hypot(r,t);bn=hypot(bn,b1->value[i]);
        }
        CHECK(r<=2e-6*bn);
        if(shell==2){
            LIS_PRECON cached=s->sequence_precon;
            LIS_INT dim;
            CHECK(cached && iter>1);
            CHECK(lis_solver_enrich_mfamg_basis(A,s,b1,1,9,1e-5)==LIS_ERR_ILL_ARG);
            s->sequence_true_residual_valid=LIS_FALSE;
            CHECK(!lis_solver_enrich_mfamg_basis(A,s,x,1,9,1e-5));
            s->sequence_true_residual_valid=LIS_TRUE;
            CHECK(lis_solver_enrich_mfamg_basis(A,s,x,1,17,1e-5)==LIS_ERR_ILL_ARG);
            CHECK(!lis_solver_enrich_mfamg_basis(A,s,x,iter,8,1e-5));
            CHECK(!lis_solver_enrich_mfamg_basis(A,s,x,1,6,1e-5));
            CHECK(s->sequence_precon==cached);
            CHECK(!lis_solver_enrich_mfamg_basis(A,s,x,1,8,1e-5));
            CHECK(!lis_solver_get_amg_coarse_basis_dim(s,&dim) && dim==(step<2?7:8));
            /* Scaling A alone gives the same direction on the second solve. */
            CHECK(s->sequence_precon==(step%2?cached:NULL));
            CHECK(s->mfamg_node_map_n==n && !memcmp(s->mfamg_node_map,pair,n*sizeof(*pair)));
        }
        if(shell==4) { /* steps 1 and 3 reuse the hierarchy of an older matrix */
            LIS_INT dim;
            CHECK(s->sequence_precon_age==step%2);
            if(step==1) {
                CHECK(!lis_solver_enrich_mfamg_basis(A,s,x,1,8,1e-5));
                CHECK(!lis_solver_get_amg_coarse_basis_dim(s,&dim) && dim==7 && !s->sequence_precon);
            }
        }
        for(q=0;q<A->nnz;++q) A->value[q]*=1.5;
        CHECK(!lis_matrix_mark_values_changed(A));
        if(shell==4 && step!=1)
            CHECK(lis_solver_enrich_mfamg_basis(A,s,x,1,9,1e-5)==LIS_ERR_ILL_ARG);
        if(shell==2 && step%2)
            CHECK(lis_solver_enrich_mfamg_basis(A,s,x,1,9,1e-5)==LIS_ERR_ILL_ARG);
    }
#undef NODE
    ok=1;
done:
    if(s) lis_solver_destroy(s);
    for(q=0;q<6;++q) if(z[q]) lis_vector_destroy(z[q]);
    if(b1) lis_vector_destroy(b1);
    if(x) lis_vector_destroy(x);
    if(A) lis_matrix_destroy(A);
    free(xyz);free(eq);free(cls);free(pair);free(full);
    return ok;
}

/* A wall three nodes thick, whose nodes are joined while the coupling through it
 * is stiff. New values may split them; the hierarchy stays and has to work. */
static int wall(int refresh)
{
    enum { M=24,N=3*M*M*3 };
    const double stiff[5]={400,1,900,4,4};
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,z[3]={NULL};
    LIS_SOLVER s=NULL;
    LIS_INT iter,status;
    int i,j,k,d,e,p,q,step,ok=0;
    char options[180];
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,N));
    for(step=0;step<5;++step) {
        double r=0,bn=0;
        for(i=0;i<M;++i) for(j=0;j<M;++j) for(k=0;k<3;++k) for(p=0;p<3;++p) {
            int row=3*((i*M+j)*3+k)+p,at[3]={i,j,k},size[3]={M,M,3},jump[3]={9*M,9,3};
            double sum=(i==0)+(step==4 && row==0?.1:0.);
            for(d=0;d<3;++d) for(e=-1;e<2;e+=2) {
                double c=d==2?stiff[step]*(i<M/2?1:.5):1+.3*((p+d)%3);
                if(at[d]+e<0 || at[d]+e>=size[d]) continue;
                if(d==0 && ((at[0]<M/2)!=(at[0]+e<M/2))) c*=2;
                sum+=c;
                if(!step) CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row+e*jump[d],-c,A));
                else for(q=A->ptr[row];q<A->ptr[row+1];++q) if(A->index[q]==row+e*jump[d]) A->value[q]=-c;
            }
            if(!step) CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row,sum,A));
            else for(q=A->ptr[row];q<A->ptr[row+1];++q) if(A->index[q]==row) A->value[q]=sum;
        }
        if(!step) {
            CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
            CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
            for(i=0;i<N;++i) b->value[i]=1+i%5;
            for(q=0;q<3;++q) {
                CHECK(!lis_vector_duplicate(A,&z[q]));
                for(i=0;i<N;++i) z[q]->value[i]=i%3==q;
            }
            snprintf(options,sizeof(options),"-i cg -p mfamg -mfamg_block_size 3 "
                "-mfamg_smoothed_aggregation 2 -mfamg_sa_refresh %d -tol 1e-8 -maxiter 100",refresh);
            CHECK(!lis_solver_create(&s) && !lis_solver_set_option(options,s));
            CHECK(!lis_solver_set_near_nullspace(s,3,z));
        } else CHECK(!lis_matrix_mark_values_changed(A));
        lis_vector_set_all(0.,x);
        CHECK(!lis_solve_sequence(A,b,x,s));
        CHECK(!lis_solver_get_iter(s,&iter) && !lis_solver_get_status(s,&status));
        printf("wall refresh %d stiffness %g: %d iterations, %d refreshes, %d local rows\n",
            refresh,stiff[step],(int)iter,(int)lis_precon_mfamg_sa_refreshes(s->sequence_precon),
            (int)lis_precon_mfamg_sa_local_rows(s->sequence_precon));
        CHECK(status==0 && iter<=20);
        CHECK(lis_precon_mfamg_sa_refreshes(s->sequence_precon)==step);
        if(refresh==2 && step==4) CHECK(lis_precon_mfamg_sa_local_rows(s->sequence_precon)==1);
        for(i=0;i<N;++i) {
            double t=b->value[i];
            for(q=A->ptr[i];q<A->ptr[i+1];++q) t-=A->value[q]*x->value[A->index[q]];
            r=hypot(r,t);bn=hypot(bn,b->value[i]);
        }
        CHECK(r<=2e-8*bn);
    }
    ok=1;
done:
    if(s) lis_solver_destroy(s);
    for(q=0;q<3;++q) if(z[q]) lis_vector_destroy(z[q]);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    if(A) lis_matrix_destroy(A);
    return ok;
}

/* Run by hand with LIS_OPENCL=1, and without switches that disable it: the hierarchy stays on the device, takes new
 * values, and is replaced after a new setup. */
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI)
extern void lis_opencl_mfamg_kept(int *unchanged,int *written);
static int on(const char *name) { const char *v=getenv(name);return v && !strcmp(v,"1"); }
static int off(const char *name) { return getenv(name) && !on(name); }
static int device_cache(int map)
{
    enum { M=12 };
    static const int same[]={0,1,1,1,2,2},written[]={0,0,1,2,2,2};
    static const double scale[]={1,1,4,1,1,1};
    LIS_MATRIX A=grid(M,0,0);
    LIS_VECTOR b=NULL,x=NULL,z[3]={NULL};
    LIS_SOLVER s=NULL;
    LIS_INT status,*node=NULL;
    double *start=malloc(A->nnz*sizeof(double));
    int i,q,step,k0,w0,k,w,ok=0,n=A->n;
    if(!on("LIS_OPENCL") || off("LIS_OPENCL_CG") || off("LIS_OPENCL_MFAMG_NEAR_NULLSPACE") ||
       off("LIS_OPENCL_MFAMG_CACHE") || off("LIS_OPENCL_CONTEXT_CACHE")) { ok=1;goto done; }
    CHECK(start && (node=malloc(n*sizeof(*node))));
    memcpy(start,A->value,A->nnz*sizeof(double));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i cg -p mfamg -mfamg_block_size 3 -mfamg_smoothed_aggregation 2 "
                                 "-tol 1e-9 -maxiter 100",s));
    for(q=0;q<3;++q) {
        CHECK(!lis_vector_duplicate(A,&z[q]));
        for(i=0;i<n;++i) z[q]->value[i]=i%3==q;
    }
    CHECK(!lis_solver_set_near_nullspace(s,3,z));
    if(map) {
        for(i=0;i<n;++i) node[i]=i/3%5?n-i/3:-1;
        CHECK(!lis_solver_set_mfamg_node_map(s,n,node));
    }
    lis_opencl_mfamg_kept(&k0,&w0);
    for(step=0;step<6;++step) { /* 1, 4: new b only; 2, 3: new values; 5: new basis */
        double r=0,bn=0;
        if(step==2 || step==3) {
            for(i=0;i<A->nnz;++i) A->value[i]=scale[step]*start[i];
            for(i=0;step==2 && i<n;++i) for(q=A->ptr[i];q<A->ptr[i+1];++q)
                if(A->index[q]==i) A->value[q]+=.1*(1+i%2);
            CHECK(!lis_matrix_mark_values_changed(A));
        }
        if(step==5) {
            for(i=0;i<n;++i) z[0]->value[i]*=1+i%2;
            CHECK(!lis_solver_set_near_nullspace(s,3,z));
        }
        for(i=0;i<n;++i) b->value[i]=1.+(i*(7+step))%5;
        lis_vector_set_all(0.,x);
        CHECK(!lis_solve_sequence(A,b,x,s));
        lis_solver_get_status(s,&status);
        for(i=0;i<n;++i) {
            double t=b->value[i];
            for(q=A->ptr[i];q<A->ptr[i+1];++q) t-=A->value[q]*x->value[A->index[q]];
            r=hypot(r,t);bn=hypot(bn,b->value[i]);
        }
        lis_opencl_mfamg_kept(&k,&w);
        printf("device hierarchy map=%d step=%d: kept %d, written %d\n",map,step,k-k0,w-w0);
        CHECK(status==0 && r<=1e-8*bn && k-k0==same[step] && w-w0==written[step]);
    }
    ok=1;
done:
    for(q=0;q<3;++q) if(z[q]) lis_vector_destroy(z[q]);
    if(s) lis_solver_destroy(s);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    lis_matrix_destroy(A);free(start);free(node);
    return ok;
}
#else
static int device_cache(int map) { (void)map;return 1; }
#endif

/* A solve projected past the limit ends early with LIS_MAXITER; one that is
 * within it, or has the check switched off, converges as before. */
static int slow(void)
{
    LIS_MATRIX A=grid(14,0,0);
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER s=NULL;
    LIS_INT iter,status,full;
    lis_slow_guard g={0,0,0};
    int i,stop,ok=0;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    for(i=0;i<A->n;++i) b->value[i]=1.+(i*7)%5;
    CHECK(!lis_solver_create(&s));
    CHECK(lis_solver_set_option("-projected_maxiter -2",s));
    CHECK(lis_solver_set_option("-projected_maxiter x",s));
    CHECK(!lis_solver_set_option("-i cg -p jacobi -tol 1e-12 -maxiter 1000",s));
    lis_vector_set_all(0.,x);CHECK(!lis_solve(A,b,x,s));
    lis_solver_get_iter(s,&full);lis_solver_get_status(s,&status);
    CHECK(status==0 && full>40);
    CHECK(!lis_solver_set_option("-projected_maxiter 25",s));
    lis_vector_set_all(0.,x);CHECK(!lis_solve(A,b,x,s));
    lis_solver_get_iter(s,&iter);lis_solver_get_status(s,&status);
    CHECK(status==LIS_MAXITER && iter<full);
    CHECK(!lis_solver_set_option("-projected_maxiter 1000",s));
    lis_vector_set_all(0.,x);CHECK(!lis_solve(A,b,x,s));
    lis_solver_get_iter(s,&iter);lis_solver_get_status(s,&status);
    CHECK(status==0 && iter==full);
    /* no progress at all, and a rate of 0.5 */
    for(i=1,stop=0;i<100 && !stop;++i) stop=lis_slow_check(&g,i,1.,1e-8,300);
    CHECK(stop && i==LIS_SLOW_WARMUP+LIS_SLOW_PATIENCE);
    for(i=1,stop=0;i<27 && !stop;++i) stop=lis_slow_check(&g,i,ldexp(1.,-i),1e-8,40);
    CHECK(!stop);
    ok=1;
done:
    if(s) lis_solver_destroy(s);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    lis_matrix_destroy(A);
    return ok;
}

/* A predicted start saves iterations with a residual target relative to b. */
static int predicted_start(LIS_MATRIX A,LIS_VECTOR p,const char *method)
{
    LIS_SOLVER s=NULL;
    LIS_VECTOR b=NULL,x=NULL,o=NULL;
    LIS_INT i,choice,iter[2]={0,0};
    int ok=0;
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-p jacobi -restart 60 -conv_cond nrm2_b -tol 1e-8 -maxiter 500",s));
    CHECK(!lis_solver_set_option((char *)method,s));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&o));
    CHECK(!lis_matvec(A,p,b));
    for(i=0;i<A->n;i++){b->value[i]*=1+1e-5*(i%7);o->value[i]=0;}
    for(i=0;i<2;i++){
        lis_vector_set_all(0.,x);
        if(i)CHECK(!lis_solver_predict_newton(A,b,x,p,o,&choice) && choice==2);
        CHECK(!lis_solve_sequence(A,b,x,s) && !s->retcode && s->sequence_true_relative_residual<=1e-8);
        CHECK(!lis_solver_get_iter(s,&iter[i]));
    }
    CHECK(3*iter[1]<2*iter[0]);
    ok=1;
done:
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(o)lis_vector_destroy(o);
    return ok;
}

/* Exercise all five sequence helpers together. The grid is an algebraic
 * test operator. Give it cylindrical coordinates to check the basis. */
static int adaptive_sequence(void)
{
    enum { M=7,N=M*M*M };
    LIS_MATRIX A=grid(M,0,0),B=grid(M,0,0);
    LIS_SOLVER s=NULL;
    LIS_VECTOR b=NULL,x=NULL,p=NULL,o=NULL;
    double xyz[3*N],normal[3*N],offset[N],origin[3]={10,0,0};
    int64_t eq[3*N];
    int32_t cls[3*N];
    LIS_INT i,k,choice,modes,degree,policy,added;
    LIS_AMG_BASIS_DIAGNOSTICS diag;
    int ok=0;
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i gcrodr -restart 24 -p mfamg -mfamg_block_size 3 "
        "-mfamg_smoothed_aggregation 2 -mfamg_sa_refresh 2 -tol 1e-8 -maxiter 150",s));
    CHECK(!lis_solver_set_gcrodr_recycle(s,3,.9,.1));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    CHECK(!lis_vector_duplicate(A,&p) && !lis_vector_duplicate(A,&o));
    for(i=0;i<N;i++){
        double t=(i%M-3)*.1;
        offset[i]=(i/(M*M)-3)*.02;
        normal[3*i]=2*cos(t);normal[3*i+1]=2*sin(t);normal[3*i+2]=0;
        xyz[3*i]=(10+offset[i])*cos(t);xyz[3*i+1]=(10+offset[i])*sin(t);
        xyz[3*i+2]=(i/M)%M-3;
        for(k=0;k<3;k++){
            eq[3*i+k]=i;cls[3*i+k]=k;
            p->value[3*i+k]=i%11-k;
        }
    }
    CHECK(!lis_solver_prepare_amg_curved_shell_basis(A,s,N,xyz,eq,cls,normal,offset,origin,1e-9,&diag));
    CHECK(diag.input_count==12 && diag.accepted_count>6);
    normal[0]=normal[1]=0;
    CHECK(lis_solver_prepare_amg_curved_shell_basis(A,s,N,xyz,eq,cls,normal,offset,origin,1e-9,NULL)==LIS_ERR_ILL_ARG);
    CHECK(s->amg_coarse_basis_dim==diag.accepted_count);
    lis_vector_set_all(0.,o);lis_vector_set_all(0.,x);
    CHECK(!lis_matvec(A,p,b));
    CHECK(!lis_vector_scale(2.,b));
    CHECK(!lis_solver_predict_newton(A,b,x,p,o,&choice) && choice==3);
    CHECK(!lis_solver_predict_newton(A,b,x,p,o,&choice) && choice==0);
    lis_vector_set_all(0.,b);
    CHECK(!lis_solver_predict_newton(A,b,x,p,o,&choice) && choice==1);
    CHECK(!lis_matvec(A,p,b));
    CHECK(!lis_solver_predict_newton(A,b,x,p,o,&choice) && choice==2);
    CHECK(predicted_start(A,p,"-i cg") && predicted_start(A,p,"-i gmres"));
    CHECK(predicted_start(A,p,"-i fgmres") && predicted_start(A,p,"-i gcrodr"));
    CHECK(predicted_start(A,p,"-i fgcrodr"));
    CHECK(!lis_solver_set_option("-i fgmres",s));
    for(i=0;i<A->n;i++)b->value[i]=1+(i*17)%11;
    for(k=B->ptr[0];k<B->ptr[1];k++)if(!B->index[k])B->value[k]+=.25;
    CHECK(!lis_matrix_mark_values_changed(B));
    CHECK(lis_solver_tune_mfamg(A,B,o,s,6,2,&modes,&degree,&policy)==LIS_ERR_ILL_ARG);
    CHECK(s->amg_coarse_basis_dim==diag.accepted_count);
    CHECK(!lis_solver_tune_mfamg(A,B,b,s,6,2,&modes,&degree,&policy));
    CHECK((modes==6 || modes==diag.accepted_count) && degree>=1 && degree<=2 && policy>=0 && policy<=2);
    printf("tune: %d modes, degree %d, refresh %d\n",modes,degree,policy);
    CHECK(!lis_solver_set_option("-i gcrodr",s));
    CHECK(!lis_solver_set_option("-mfamg_sa_refresh 2",s));
    lis_vector_set_all(0.,x);
    CHECK(!lis_solve_sequence(A,b,x,s) && !s->retcode);
    memcpy(A->value,B->value,(size_t)A->nnz*sizeof(double));
    CHECK(!lis_matrix_mark_values_changed(A));
    lis_vector_set_all(0.,x);
    CHECK(!lis_solve_sequence(A,b,x,s) && !s->retcode);
    CHECK(lis_precon_mfamg_sa_local_rows(s->sequence_precon)==1);
    CHECK(s->sequence_true_relative_residual<=1e-8);
    CHECK(!lis_solver_recycle_mfamg_basis(A,s,modes,1e-8,&added) && !added);
    /* Also after a solve that reused the hierarchy of an older matrix. */
    CHECK(!lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_MANUAL));
    CHECK(!lis_solver_set_sequence_precon_max_age(s,2));
    for(i=0;i<A->nnz;i++)A->value[i]*=1.01;
    CHECK(!lis_matrix_mark_values_changed(A));
    CHECK(lis_solver_recycle_mfamg_basis(A,s,modes+1,1e-8,&added)==LIS_ERR_ILL_ARG);
    lis_vector_set_all(0.,x);
    CHECK(!lis_solve_sequence(A,b,x,s) && !s->retcode && s->sequence_precon_age==1);
    CHECK(!lis_solver_recycle_mfamg_basis(A,s,modes+1,1e-8,&added));
    CHECK(added==1 && s->amg_coarse_basis_dim==modes+1 && s->recycle_valid && !s->sequence_precon);
    lis_vector_set_all(0.,x);
    CHECK(!lis_solve_sequence(A,b,x,s) && !s->retcode && s->sequence_true_relative_residual<=1e-8);
    CHECK(!lis_solver_set_sequence_precon_max_age(s,0));
    CHECK(!lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    for(i=0;i<A->nnz;i++)A->value[i]*=1.1;
    CHECK(!lis_matrix_mark_values_changed(A));
    lis_vector_set_all(0.,x);
    CHECK(!lis_solve_sequence(A,b,x,s) && !s->retcode);
    CHECK(lis_precon_mfamg_sa_local_rows(s->sequence_precon)==-1);
    ok=1;
done:
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(p)lis_vector_destroy(p);
    if(o)lis_vector_destroy(o);
    lis_matrix_destroy(A);lis_matrix_destroy(B);
    return ok;
}

/* Feedback policy with smoothed aggregation. A small change keeps the
 * hierarchy. A large one gives the solve up early, refreshes the hierarchy in
 * the same call and continues from x, from zero or from a warm start. */
static int feedback(const char *method,const char *cond,int bounded)
{
#ifndef USE_MPI
    LIS_MATRIX A=grid(12,0,0);
    LIS_VECTOR b=NULL,x=NULL,r=NULL,t=NULL,z[3]={NULL};
    LIS_SOLVER s=NULL;
    LIS_INT maxiter,status;
    int i,j,q,step,ok=0;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&r));
    CHECK(!lis_vector_duplicate(A,&t));
    for(i=0;i<A->n;++i) t->value[i]=1.+(i*7)%5;
    for(q=0;q<3;++q) {
        CHECK(!lis_vector_duplicate(A,&z[q]));
        for(i=0;i<A->n;++i) z[q]->value[i]=i%3==q;
    }
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i fgmres -restart 40 -p mfamg -mfamg_block_size 3 "
        "-mfamg_smoothed_aggregation 2 -tol 1e-8 -maxiter 400 -scale none",s));
    CHECK(!lis_solver_set_option((char *)method,s));
    CHECK(!lis_solver_set_option((char *)cond,s));
    CHECK(!lis_solver_set_near_nullspace(s,3,z));
    CHECK(!lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    CHECK(!lis_solver_set_sequence_mfamg_adaptive(s,8,400));
    CHECK(!lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK));
    if(s->options[LIS_OPTIONS_SOLVER]==LIS_SOLVER_CG){
        /* CG feedback is deliberately restricted to SA-MFAMG with an
         * RHS-relative target that stays fixed across a fresh recurrence. */
        CHECK(!lis_solver_set_option("-conv_cond nrm2_r",s));
        CHECK(lis_solve_sequence(A,b,x,s)==LIS_ERR_NOT_IMPLEMENTED);
        CHECK(!lis_solver_set_option("-conv_cond nrm2_b -mfamg_smoothed_aggregation 0",s));
        CHECK(lis_solve_sequence(A,b,x,s)==LIS_ERR_NOT_IMPLEMENTED);
        CHECK(!lis_solver_set_option("-mfamg_smoothed_aggregation 2",s));
    }
    maxiter=s->options[LIS_OPTIONS_MAXITER];
    for(step=0;step<5;++step) {
        const int large=step==2 || step==4;
        LIS_REAL rn,bn;
        LIS_INT remaining=50;
        if(step) { /* stiffness of the couplings of half the grid */
            static const double k[5]={1.,1.01,.01,.0101,1.};
            for(i=0;i<A->n;++i) {
                double sum=.01;
                int diag=-1;
                for(j=A->ptr[i];j<A->ptr[i+1];++j) {
                    int c=A->index[j];
                    if(c==i) diag=j;
                    if(c/3==i/3) continue;
                    A->value[j]=i<A->n/2 || c<A->n/2?-k[step]:-1.;
                    sum-=A->value[j];
                }
                A->value[diag]=sum;
            }
            CHECK(!lis_matrix_mark_values_changed(A));
        }
        CHECK(!lis_matvec(A,t,b));
        for(i=0;i<A->n;++i) x->value[i]=step<4?0.:.9*t->value[i]; /* 4: warm start */
        if(bounded){
            CHECK(!lis_solve_sequence_bounded(A,b,x,s,&remaining));
            CHECK(remaining>=0 && remaining<50);
            if(large)CHECK(50-remaining>s->iter);
        }else CHECK(!lis_solve_sequence(A,b,x,s));
        CHECK(!lis_solver_get_status(s,&status) && status==0);
        CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1.,r));
        CHECK(!lis_vector_nrm2(r,&rn) && !lis_vector_nrm2(b,&bn) && rn<=1e-8*bn);
        printf("feedback %s %s step %d: attempts %d age %d iterations %d true residual %.3g\n",
            method,cond,step,(int)s->sequence_diag_attempts,(int)s->sequence_precon_age,
            (int)s->iter,(double)(rn/bn));
        CHECK(s->sequence_diag_attempts==(large?2:1) && s->sequence_diag_precon_rebuilds==0);
        CHECK(s->sequence_diag_first_retcode==(large?LIS_MAXITER:LIS_SUCCESS));
        CHECK(s->sequence_precon_age==(step==1 || step==3));
        CHECK(s->iter<40);
        CHECK(s->options[LIS_OPTIONS_MAXITER]==maxiter && s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]==1e-8);
    }
    if(bounded){
        LIS_INT remaining=1;
        CHECK(!lis_vector_set_all(0.,x));
        CHECK(!lis_solve_sequence_bounded(A,b,x,s,&remaining));
        CHECK(!remaining && s->sequence_diag_attempts==1 &&
              s->retcode!=LIS_SUCCESS && s->options[LIS_OPTIONS_MAXITER]==maxiter);
    }
    ok=1;
done:
    if(s) lis_solver_destroy(s);
    for(q=0;q<3;++q) if(z[q]) lis_vector_destroy(z[q]);
    if(r) lis_vector_destroy(r);
    if(t) lis_vector_destroy(t);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    lis_matrix_destroy(A);
    return ok;
#else
    return 1;
#endif
}

#if !defined(USE_MPI) && !defined(_LONG__DOUBLE) && !defined(_QUAD_PRECISION)
/* Reproducible, opt-in timing on a smoothly varying synthetic SPD sequence.
 * The driver sees a zero guess at every call and independently certifies
 * every solution. Excludes matrix/RHS assembly, includes all driver work. */
static int bench_adaptive_tuning(int flags){
    LIS_MATRIX A=grid(18,0,0);
    LIS_VECTOR b=NULL,x=NULL,r=NULL,t=NULL,z[3]={NULL};
    lis_adaptive_session *s=NULL;
    lis_adaptive_report report;
    lis_adaptive_tuning_report tuning;
    double seconds=0,worst=0;
    int i,q,step,ok=0,iters=0,reused=0,predicts=0,skip=0;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&r));
    CHECK(!lis_vector_duplicate(A,&t));
    for(q=0;q<3;q++){
        CHECK(!lis_vector_duplicate(A,&z[q]));
        for(i=0;i<A->n;i++)z[q]->value[i]=i%3==q;
    }
    CHECK(!lis_adaptive_create(LIS_ADAPT_SPD|LIS_ADAPT_HISTORY|LIS_ADAPT_EARLY_EXIT|flags,&s));
    CHECK(!lis_adaptive_set_mfamg(s,3,z,3,NULL));
    for(step=0;step<8;step++){
        LIS_REAL rn,bn;
        if(step){
            for(i=0;i<A->nnz;i++)A->value[i]*=1.01;
            CHECK(!lis_matrix_mark_values_changed(A));
        }
        for(i=0;i<A->n;i++)t->value[i]=1.+(i*7)%5+step*.02*(i%3-1);
        CHECK(!lis_matvec(A,t,b) && !lis_vector_set_all(0.,x));
        double start=lis_wtime();
        CHECK(!lis_adaptive_solve(s,A,b,x,1e-8,300,&report));
        seconds+=lis_wtime()-start;
        CHECK(!lis_adaptive_get_tuning(s,&tuning));
        CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1.,r));
        CHECK(!lis_vector_nrm2(r,&rn) && !lis_vector_nrm2(b,&bn) && rn<=1e-8*bn);
        worst=fmax(worst,rn/bn);
        iters+=report.iterations;
        reused+=tuning.mfamg_age>0;
        predicts+=tuning.prediction_used>0;
        skip+=!report.attempts;
    }
    printf("BENCH flags=%d n=%d steps=8 ms=%.2f iters=%d reused=%d predicts=%d skip=%d maxres=%.3g\n",flags,A->n,1000*seconds,iters,reused,predicts,skip,worst);
    ok=1;
done:
    lis_adaptive_destroy(s);
    for(q=0;q<3;q++)if(z[q])lis_vector_destroy(z[q]);
    if(r)lis_vector_destroy(r);
    if(t)lis_vector_destroy(t);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    lis_matrix_destroy(A);return ok;
}
#endif

int main(int argc,char **argv)
{
    int ok=1,d;
    lis_initialize(&argc,&argv);
    if(getenv("LIS_BENCH_ADAPTIVE_TUNING")){
#if !defined(USE_MPI) && !defined(_LONG__DOUBLE) && !defined(_QUAD_PRECISION)
        int i,j,flags[3]={0,LIS_ADAPT_MFAMG_FEEDBACK,LIS_ADAPT_MFAMG_FEEDBACK|LIS_ADAPT_PREDICT};
        for(i=0;i<3;i++)for(j=0;j<3;j++)ok&=bench_adaptive_tuning(flags[(i+j)%3]);
        lis_finalize();return !ok;
#else
        lis_finalize();return 77;
#endif
    }
    for(d=1;d<=4;++d) ok&=run(12,3,0,d,3,d==1?30:22);
    ok&=run(12,1,0,2,1,40);   /* scalar blocks, one mode */
    ok&=run(12,4,0,2,3,40);   /* dependent mode */
    ok&=run(12,3,1,2,3,40);   /* isolated node */
    ok&=run(4,3,0,2,3,40);    /* one dense level */
    ok&=run(12,3,0,2,2,60);   /* blocks that ignore the nodes */
    ok&=run(11,3,0,2,2,60);   /* block size does not divide n */
    for(d=0;d<3;++d) ok&=uneven(d,0) & uneven(d,1);
    ok&=refresh(3,0,3,0);
    ok&=refresh(1,0,1,0);   /* scalar blocks */
    ok&=refresh(4,0,3,0);   /* dependent mode */
    ok&=refresh(3,1,3,0);   /* isolated node, then another pattern */
    ok&=refresh(3,0,3,1);   /* node map with empty slots */
    ok&=adaptive_sequence();
    ok&=contact(0,1) & contact(1,1);
    ok&=contact(0,2) & contact(1,2);
    ok&=thin(1.,16,0,NULL);
    ok&=thin(.2,20,0,NULL);
    ok&=wall(1) & wall(2);
    ok&=thin(.125,32,1,NULL);
    ok&=thin(.125,32,2,NULL);
    ok&=thin(.125,32,3,NULL);
    ok&=thin(.125,32,3,"-i gmres -restart 50");
    ok&=thin(.125,32,3,"-i fgmres -restart 50");
    ok&=thin(.125,32,3,"-i gcrodr -restart 50 -gcrodr_keep 4");
    ok&=thin(.125,32,3,"-i fgcrodr -restart 50 -fgcrodr_k 4 -fgcrodr_intra 1 -fgcrodr_projected_relative 1");
    ok&=thin(.125,32,4,NULL);   /* learning with a reused hierarchy */
    ok&=slow();
    ok&=feedback("-i fgmres","-conv_cond nrm2_r",0) & feedback("-i fgmres","-conv_cond nrm2_b",0);
    ok&=feedback("-i cg","-conv_cond nrm2_b",0);
    ok&=feedback("-i cg","-conv_cond nrm2_b",1);
    ok&=feedback("-i fgmres","-conv_cond nrm2_b",1);
    ok&=single();
    ok&=device_cache(0) & device_cache(1);
    ok&=refusals();
    puts(ok?"PASS: smoothed-aggregation MFAMG":"FAIL: smoothed-aggregation MFAMG");
    lis_finalize();
    return !ok;
}
#endif
