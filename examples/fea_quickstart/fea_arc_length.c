/* Arc-length continuation, application-side reference on a coupled
 * softening spring model. Fully bordered Newton correction avoids
 * inversion of the singular structural tangent at the simple fold. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <errno.h>
#include <float.h>
#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define TRY(e) do{rc=(e);if(rc)goto done;}while(0)
struct config {int n,steps,maxiter,correctors,plane,start_fold,truss,precon,diagnose;double ds,min_ds,max_ds,alpha;};
struct work {LIS_MATRIX A;LIS_VECTOR b,x;LIS_SOLVER s;long long calls,applications;double pc_time;};
#ifdef FEA_ARC_TESTING
/* Test-only one-shot faults. No command-line option or production state.
 * Inject only during the first corrector of the second accepted step. */
enum arc_fault {ARC_FAULT_NONE, ARC_FAULT_SETUP, ARC_FAULT_CALLBACK, ARC_FAULT_TRIAL};
static enum arc_fault test_fault;
static int test_step, test_fired, test_callback_pending;
#endif
static int array_model(const struct config *c){return c->truss>=2;}
static double height(const struct config *c,int i){return c->truss>=3?0.5+0.015*sin(0.37*i):0.5;}
static int network(const struct config *c){return c->truss==4;}
static double edge_stiffness(int i){return 1.5+0.2*cos(0.13*i);}
static double stiffness(int i){return 1+0.2*sin(0.17*i);}
static double pattern(const struct config *c,int i){return array_model(c)?stiffness(i):i==0?1:0;}
static double cell_load(const struct config *c,int i,double u){
    double h=height(c,i),y=h-u,L=hypot(1,y),L0=hypot(1,h);
    return 20*stiffness(i)*y*(1/L-1/L0);
}
static double cell_tangent(const struct config *c,int i,double u){
    double h=height(c,i),L=hypot(1,h-u),L0=hypot(1,h);
    return 20*stiffness(i)*(1/L0-1/(L*L*L));
}
static double spring(const struct config *c,int i){return array_model(c)?8+0.1*(i%3):2+0.1*(i%3);}
static double dot(const double *a,const double *b,const struct config *c)
{
    double z=0;int i;for(i=0;i<c->n;i++)z+=a[i]*b[i]/c->n;
    return z+c->alpha*c->alpha*a[c->n]*b[c->n];
}
static double norm(const double *a,int n)
{
    double z=0;int i;for(i=0;i<n;i++)z=hypot(z,a[i]);return z;
}
/* Two pin-jointed bars, half-span a=1, initial rise h=0.5,
 * axial EA=10, guided apex (vertical displacement u). Lagrangian
 * axial engineering strain, with current direction cosine. */
static double load_curve(const struct config *c,double u)
{
    if(c->truss){
        double y=0.5-u,L=hypot(1,y),L0=hypot(1,0.5);
        return 20*y*(1/L-1/L0);
    }
    return u-u*u*u;
}
static double load_tangent(const struct config *c,double u)
{
    if(c->truss){
        double L=hypot(1,0.5-u),L0=hypot(1,0.5);
        return 20*(1/L0-1/(L*L*L));
    }
    return 1-3*u*u;
}
static double first_fold(const struct config *c)
{
    return c->truss?0.5-sqrt(pow(hypot(1,0.5),2.0/3)-1):sqrt(1.0/3);
}
static void force(const double *z,double *f,const struct config *c)
{
    int i,n=c->n;double v;long double master=(array_model(c)?cell_load(c,0,z[0]):load_curve(c,z[0]))-pattern(c,0)*z[n];
    for(i=1;i<n;i++){
        v=spring(c,i)*(z[i]-z[0]);master-=v;
        f[i]=v+(array_model(c)?cell_load(c,i,z[i])-pattern(c,i)*z[n]:0);
    }
    f[0]=(double)master;
    if(network(c))for(i=1;i<n;i++){
        if(i>1)f[i]+=edge_stiffness(i-1)*(z[i]-z[i-1]);
        if(i+1<n)f[i]+=edge_stiffness(i)*(z[i]-z[i+1]);
    }
}
static void close_work(struct work *w)
{
    if(w->s)lis_solver_destroy(w->s);
    if(w->x)lis_vector_destroy(w->x);
    if(w->b)lis_vector_destroy(w->b);
    if(w->A)lis_matrix_destroy(w->A);
}
static LIS_INT open_work(struct work *w,const struct config *c)
{
    LIS_INT rc,*ptr=NULL,*idx=NULL,k=0;LIS_SCALAR *v=NULL;
    int n=c->n,i,j;char options[160];
    TRY(lis_matrix_create(LIS_COMM_WORLD,&w->A));TRY(lis_matrix_set_size(w->A,0,n+1));
    TRY(lis_matrix_malloc_csr(n+1,network(c)?7*n-5:array_model(c)?5*n-1:4*n,&ptr,&idx,&v));
    ptr[0]=0;
    for(j=0;j<=n;j++){idx[k]=j;v[k++]=0;}
    for(i=1;i<n;i++){
        ptr[i]=k;idx[k]=0;v[k++]=0;
        if(network(c)&&i>1){idx[k]=i-1;v[k++]=0;}
        idx[k]=i;v[k++]=0;
        if(network(c)&&i+1<n){idx[k]=i+1;v[k++]=0;}
        if(array_model(c)){idx[k]=n;v[k++]=0;}
    }
    ptr[n]=k;for(j=0;j<=n;j++){idx[k]=j;v[k++]=0;}ptr[n+1]=k;
    TRY(lis_matrix_set_csr(k,ptr,idx,v,w->A));ptr=NULL;idx=NULL;v=NULL;
    TRY(lis_matrix_assemble(w->A));w->A->is_sorted=LIS_TRUE;
    TRY(lis_vector_duplicate(w->A,&w->b));TRY(lis_vector_duplicate(w->A,&w->x));
    if(array_model(c)||c->precon){rc=LIS_SUCCESS;goto done;}
    TRY(lis_solver_create(&w->s));
    snprintf(options,sizeof(options),"-i fgmres -p none -scale none -restart 30 -maxiter %d -tol 1e-12",c->maxiter);
    TRY(lis_solver_set_option(options,w->s));
done:
    if(ptr)lis_free(ptr);
    if(idx)lis_free(idx);
    if(v)lis_free(v);
    return rc;
}
/* Eliminate only the leaf diagonals, not K. The remaining 2x2
 * couples master and load. On the network the leaf-to-leaf springs
 * are omitted from P (including their diagonal contributions).
 * Long-double accumulation limits cancellation in the Schur sums. */
struct border_pc {LIS_MATRIX A;long double a,b,c,d,det;long long *applications;};
/* Read a leaf row, dropping each inter-leaf spring's complete
 * Laplacian contribution from P. No reliance on a fixed row length. */
static void leaf(const LIS_MATRIX A,int i,long double *diag,long double *load)
{
    int k,j,n=A->n-1;long double d=0,drop=0;
    *load=0;
    for(k=A->ptr[i];k<A->ptr[i+1];k++){
        j=A->index[k];
        if(j==i)d=A->value[k];
        else if(j==n)*load=A->value[k];
        else if(j!=0)drop+=A->value[k];
    }
    *diag=d+drop;
}
static LIS_INT pc_setup(struct border_pc *pc,LIS_MATRIX A,long long *applications)
{
    int i,n=A->n-1,k;long double a=A->value[0],b=A->value[n],c=A->value[A->ptr[n]],d=A->value[A->ptr[n]+n];
    long double di,s,t,g,scale0,scale1;
    for(i=1;i<n;i++){
        k=A->ptr[i];leaf(A,i,&di,&t);s=A->value[i];g=A->value[A->ptr[n]+i];
        if(!isfinite((double)di)||fabsl(di)<1e-12L)return LIS_BREAKDOWN;
        a-=s*A->value[k]/di;b-=s*t/di;c-=g*A->value[k]/di;d-=g*t/di;
    }
    scale0=fmaxl(fabsl(a),fabsl(b));scale1=fmaxl(fabsl(c),fabsl(d));
    if(scale0<=0||scale1<=0)return LIS_BREAKDOWN;
    pc->det=(a/scale0)*(d/scale1)-(b/scale0)*(c/scale1);
    if(!isfinite((double)pc->det)||fabsl(pc->det)<64*LDBL_EPSILON)return LIS_BREAKDOWN;
    pc->A=A;pc->a=a;pc->b=b;pc->c=c;pc->d=d;pc->det=a*d-b*c;pc->applications=applications;
    return LIS_SUCCESS;
}
static LIS_INT pc_apply(LIS_INT direction,LIS_VECTOR v,LIS_VECTOR z,void *arg)
{
    struct border_pc *pc=arg;LIS_MATRIX A=pc->A;int i,n=A->n-1,k;long double r=v->value[0],q=v->value[n],di,g,t,x,y;
    (void)direction;
    for(i=1;i<n;i++){
        k=A->ptr[i];leaf(A,i,&di,&t);g=A->value[A->ptr[n]+i];t=(long double)v->value[i]/di;
        r-=A->value[i]*t;q-=g*t;
    }
    x=(pc->d*r-pc->b*q)/pc->det;y=(pc->a*q-pc->c*r)/pc->det;
    z->value[0]=(double)x;z->value[n]=(double)y;
    for(i=1;i<n;i++){
        k=A->ptr[i];leaf(A,i,&di,&t);
        z->value[i]=(double)(((long double)v->value[i]-A->value[k]*x-t*y)/di);
    }
    for(i=0;i<=n;i++)if(!isfinite((double)z->value[i]))return LIS_BREAKDOWN;
    (*pc->applications)++;
    return LIS_SUCCESS;
}
#ifdef FEA_ARC_TESTING
static LIS_INT test_pc_apply(LIS_INT direction,LIS_VECTOR v,LIS_VECTOR z,void *arg)
{
    LIS_INT rc;LIS_SCALAR saved;
    if(!test_callback_pending)return pc_apply(direction,v,z,arg);
    test_callback_pending=0;test_fired++;
    saved=v->value[0];v->value[0]=NAN;
    rc=pc_apply(direction,v,z,arg);v->value[0]=saved;
    fprintf(stderr,"ARC_TEST_CALLBACK rc=%d\n",(int)rc);
    return rc;
}
#endif
static void fill_tangent(LIS_MATRIX A,const struct config *c,const double *z,const double *normal,double factor)
{
    int i,n=c->n,k=0;long double d=array_model(c)?cell_tangent(c,0,z[0]):load_tangent(c,z[0]);
    double scale0=array_model(c)?1.0/n:1;
    for(i=1;i<n;i++)d+=spring(c,i);
    A->value[k++]=(double)(d*scale0);
    for(i=1;i<n;i++)A->value[k++]=-spring(c,i)*scale0;
    A->value[k++]=-pattern(c,0)*scale0;
    for(i=1;i<n;i++){
        double dl=network(c)&&i>1?edge_stiffness(i-1):0,dr=network(c)&&i+1<n?edge_stiffness(i):0;
        A->value[k++]=-spring(c,i);
        if(dl>0)A->value[k++]=-dl;
        A->value[k++]=spring(c,i)+(array_model(c)?cell_tangent(c,i,z[i]):0)+dl+dr;
        if(dr>0)A->value[k++]=-dr;
        if(array_model(c))A->value[k++]=-pattern(c,i);
    }
    for(i=0;i<n;i++)A->value[k++]=factor*normal[i]/n;
    A->value[k++]=factor*c->alpha*c->alpha*normal[n];
}
/* Independent residual from the individual two-bar axial force
 * contributions, rather than the reduced closed-form load curve. */
static double element_certificate(const struct config *c,const double *z,double *scratch)
{
    int i,n=c->n,a;long double master=0;double v,h,L,L0,fy,rr=0;
    for(i=0;i<n;i++){
        h=height(c,i);L0=hypot(1,h);fy=0;
        for(a=-1;a<=1;a+=2){
            L=hypot((double)a,h-z[i]);
            fy+=(10*stiffness(i)*(L-L0)/L0)*(z[i]-h)/L;
        }
        scratch[i]=fy-pattern(c,i)*z[n];
        if(i){v=spring(c,i)*(z[i]-z[0]);scratch[i]+=v;master-=v;}
    }
    scratch[0]+=(double)master;
    if(network(c))for(i=1;i+1<n;i++){
        v=edge_stiffness(i)*(z[i+1]-z[i]);scratch[i]-=v;scratch[i+1]+=v;
    }
    for(i=0;i<n;i++)rr=fmax(rr,fabs(scratch[i]));
    return rr/fmax(1,fabs(z[n]));
}
/* Independent central directional finite difference of the assembled
 * structural residual and consistent tangent, including the load column. */
static double tangent_certificate(LIS_MATRIX A,const struct config *c,const double *z,
                                  double *plus,double *minus,double *fp,double *fm)
{
    int i,j,k,n=c->n;double h=1e-6,d,err=0,ref=0;
    fill_tangent(A,c,z,z,1);
    for(i=0;i<=n;i++){d=0.3+sin(0.37*i);plus[i]=z[i]+h*d;minus[i]=z[i]-h*d;}
    force(plus,fp,c);force(minus,fm,c);
    for(i=0;i<n;i++){
        long double p=0;for(k=A->ptr[i];k<A->ptr[i+1];k++){j=A->index[k];p+=(long double)A->value[k]*(0.3+sin(0.37*j));}
        d=(fp[i]-fm[i])/(2*h);if(i==0&&array_model(c))d/=n;
        err=hypot(err,(double)p-d);ref=hypot(ref,d);
    }
    return err/fmax(1,ref);
}
/* Diagnostic replay of each Krylov prefix on the identical frozen A/b.
 * Do not compare the elapsed time of this intentionally redundant replay.
 * Stop at first independently certified prefix, never use its iterate
 * as the continuation update. Each mode uses a fresh zero initial guess. */
static LIS_INT diagnose_prefix(struct work *w,const struct config *c)
{
    LIS_VECTOR trial=NULL,b[1]={w->b},x[1]={NULL};
    struct border_pc pc;LIS_INT rc,it,batches,ret;LIS_REAL rel[1];
    long long applications=0;int mode,m,i,j;double rn,bn;
    TRY(lis_vector_duplicate(w->A,&trial));x[0]=trial;
    for(mode=0;mode<2;mode++){
        if(mode)TRY(pc_setup(&pc,w->A,&applications));
        for(m=1;m<=c->maxiter&&m<=30;m++){
            TRY(lis_vector_set_all(0,trial));
            ret=lis_solve_block_fgmres(w->A,1,b,x,m,30,5e-11,
                    mode?pc_apply:NULL,mode?&pc:NULL,&it,&batches,rel);
            if(ret!=LIS_SUCCESS&&ret!=LIS_MAXITER&&ret!=LIS_BREAKDOWN){rc=ret;goto done;}
            rn=0;bn=0;
            for(i=0;i<w->A->n;i++){
                long double z=w->b->value[i];
                for(j=w->A->ptr[i];j<w->A->ptr[i+1];j++)
                    z-=(long double)w->A->value[j]*trial->value[w->A->index[j]];
                rn=hypot(rn,(double)z);bn=hypot(bn,w->b->value[i]);
            }
            rn=bn>0?rn/bn:rn;
            fprintf(stderr,"ARC_PREFIX,%s,%lld,%d,%d,%.17g,%d\n",
                    mode?"arrowhead":"none",w->calls,m,(int)it,rn,(int)ret);
            if((ret==LIS_SUCCESS||ret==LIS_MAXITER)&&isfinite(rn)&&rn<=5e-11)break;
        }
    }
    rc=LIS_SUCCESS;
done:
    if(trial)lis_vector_destroy(trial);
    return rc;
}
/* [K(u), -p; g_u, g_lambda]. The constraint row is allowed to be
 * nonsymmetric and its diagonal may be zero. Do not select CG or KKT
 * Schur (which assumes a positive primal diagonal). */
static LIS_INT bordered(struct work *w,const struct config *c,const double *z,
                       const double *normal,double factor,const double *rhs,
                       double *delta,long long *iterations,double *worst)
{
    LIS_MATRIX A=w->A;int n=c->n,i,j;LIS_INT rc,status,it=0,batches=0;
    double rn=0,bn=0,st;LIS_REAL rel[1]={HUGE_VAL};LIS_VECTOR b[1]={w->b},x[1]={w->x};struct border_pc pc;
    LIS_BLOCK_FGMRES_PRECON callback=c->precon?pc_apply:NULL;
#ifdef FEA_ARC_TESTING
    if(c->precon)callback=test_pc_apply;
#endif
    fill_tangent(A,c,z,normal,factor);
#ifdef FEA_ARC_TESTING
    if(test_fault==ARC_FAULT_SETUP && test_step==1 && w->calls==1 && !test_fired){
        long double di,load;int k;
        leaf(A,1,&di,&load);
        for(k=A->ptr[1];k<A->ptr[2];k++)if(A->index[k]==1)A->value[k]-=(double)di;
        test_fired++;
    }
    if(test_fault==ARC_FAULT_CALLBACK && test_step==1 && w->calls==1 && !test_fired)
        test_callback_pending=1;
#endif
    TRY(lis_matrix_mark_values_changed(A));
    for(i=0;i<=n;i++)w->b->value[i]=rhs[i];
    if(array_model(c))w->b->value[0]/=n;
    TRY(lis_vector_set_all(0,w->x));
    w->calls++;
    if(array_model(c)||c->precon){
        if(c->precon){
            st=lis_wtime();rc=pc_setup(&pc,A,&w->applications);w->pc_time+=lis_wtime()-st;
            if(rc){
                fprintf(stderr,"ARC_PC_SETUP_FAILURE code=%d\n",(int)rc);goto done;
            }
        }
        rc=lis_solve_block_fgmres(A,1,b,x,c->maxiter,30,array_model(c)?5e-11:1e-12,callback,c->precon?&pc:NULL,&it,&batches,rel);
        if(it>0)*iterations+=it;
        if(rc){fprintf(stderr,"ARC_LINEAR_FAILURE directions=%d residual=%.12g code=%d\n",(int)it,(double)rel[0],(int)rc);goto done;}
    }else{
        rc=lis_solve(A,w->b,w->x,w->s);
        if(rc!=LIS_SUCCESS&&rc!=LIS_MAXITER&&rc!=LIS_BREAKDOWN)goto done;
        {LIS_INT e=lis_solver_get_status(w->s,&status);if(e){rc=e;goto done;}}
        {LIS_INT e=lis_solver_get_iter(w->s,&it);if(e){rc=e;goto done;}}
        if(it>0)*iterations+=it;
        if(rc||status!=LIS_SUCCESS){if(!rc)rc=status;goto done;}
    }
    if(c->diagnose)TRY(diagnose_prefix(w,c));
    for(i=0;i<=n;i++){
        delta[i]=w->x->value[i];if(!isfinite(delta[i])){rc=LIS_BREAKDOWN;goto done;}
    }
    for(i=0;i<=n;i++){
        long double r=w->b->value[i];
        for(j=A->ptr[i];j<A->ptr[i+1];j++)r-=(long double)A->value[j]*delta[A->index[j]];
        rn=hypot(rn,(double)r);bn=hypot(bn,w->b->value[i]);
    }
    rn=bn>0?rn/bn:rn;
    if(!isfinite(rn)||rn>1e-10){rc=LIS_MAXITER;goto done;}
    *worst=fmax(*worst,rn);
done:
    return rc;
}
static double constraint(const struct config *c,const double *inc,const double *t,double ds)
{
    return c->plane?dot(t,inc,c)-ds:dot(inc,inc,c)-ds*ds;
}
/* A positive predictor projection alone is not sufficient to detect a
 * reversal relative to the preceding accepted increment. Use a weighted
 * secant cosine guard (heuristic, not a proof of branch identity). */
static int branch_direction(const struct config *c,const double *inc,const double *previous)
{
    double n=sqrt(dot(inc,inc,c)*dot(previous,previous,c));
    double q=dot(inc,previous,c);
    return isfinite(n)&&n>0&&isfinite(q)&&q>=0.1*n;
}
static LIS_INT run(const struct config *c)
{
    struct work w={0};int n=c->n,i,step,cor,accepted,cuts,folds=0,prevsign=1,sign;
    double *mem=NULL,*z,*old,*orient,*t,*inc,*f,*rhs,*delta;
    double ds=c->ds,used,tn,eq,g,gres,oracle,arc,projection,worst,st,load_norm=0,fd=0,min_u,max_u,element=0;
    long long iterations,all_cuts=0;LIS_INT rc;
    mem=calloc((size_t)8*(n+1),sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    old=mem;z=old+n+1;orient=z+n+1;t=orient+n+1;inc=t+n+1;f=inc+n+1;rhs=f+n+1;delta=rhs+n+1;
    TRY(open_work(&w,c));
    for(i=0;i<n;i++)load_norm=hypot(load_norm,pattern(c,i));
    if(c->start_fold){
        for(i=0;i<n;i++){old[i]=first_fold(c);orient[i]=1;}
        old[n]=load_curve(c,old[0]);
    }else orient[n]=1/c->alpha;
    puts("profile,model,constraint,step,displacement,load_factor,ds,arc_norm,equilibrium,constraint_error,branch_error,orientation,tangent_load,correctors,cutbacks,linear_iterations,max_linear_residual,wall_s,precon,linear_calls,pc_applications,pc_setup_s,tangent_fd,element_residual,min_u,max_u,dof,nnz");
    for(step=0;step<c->steps;step++){
#ifdef FEA_ARC_TESTING
        test_step=step;
#endif
        if(c->diagnose)fprintf(stderr,"ARC_PREFIX_STEP,%d\n",step);
        cuts=0;iterations=0;worst=0;w.calls=0;w.applications=0;w.pc_time=0;st=lis_wtime();
        memset(rhs,0,(size_t)(n+1)*sizeof(*rhs));rhs[n]=1;
        /* Predictor at the last accepted point. At an exact simple
         * fold, this full bordered solve remains regular. */
        TRY(bordered(&w,c,old,orient,1,rhs,t,&iterations,&worst));
        tn=sqrt(dot(t,t,c));
        if(!isfinite(tn)||tn<=0){rc=LIS_BREAKDOWN;goto done;}
        for(i=0;i<=n;i++)t[i]/=tn;
        if(dot(t,orient,c)<=0){rc=LIS_BREAKDOWN;goto done;}
        sign=t[n]>1e-9?1:t[n]<-1e-9?-1:0;
        if(sign&&sign!=prevsign){folds++;prevsign=sign;}
        for(;;){
            used=ds;accepted=0;
            for(i=0;i<=n;i++)z[i]=old[i]+used*t[i];
            for(cor=0;cor<=c->correctors;cor++){
                force(z,f,c);eq=norm(f,n)/fmax(1,fabs(z[n])*load_norm);
                for(i=0;i<=n;i++)inc[i]=z[i]-old[i];
                g=constraint(c,inc,t,used);
                gres=fabs(g)/(c->plane?used:used*used);
                projection=dot(inc,t,c);
                if(isfinite(eq)&&isfinite(gres)&&eq<=1e-10&&gres<=1e-10&&projection>0){
                    /* A plane constrains projection, not the chord length.
                     * Reject an excessive transverse corrector before publishing
                     * a distant equilibrium on the same curve. This is a local
                     * trust-region heuristic, not general branch identification. */
                    arc=sqrt(dot(inc,inc,c));
                    if(!isfinite(arc)||arc<=0||(c->plane&&arc>1.5*used)){
                        fprintf(stderr,"ARC_BRANCH_LENGTH_REJECT step=%d arc=%.12g ds=%.12g\n",step,arc,used);break;
                    }
                    if(step>0&&!branch_direction(c,inc,orient)){
                        fprintf(stderr,"ARC_BRANCH_ANGLE_REJECT step=%d\n",step);break;
                    }
                    accepted=1;break;
                }
                if(cor==c->correctors||!isfinite(eq)||!isfinite(gres))break;
                for(i=0;i<n;i++)rhs[i]=-f[i];
                rhs[n]=-g;
                rc=bordered(&w,c,z,c->plane?t:inc,c->plane?1:2,rhs,delta,&iterations,&worst);
                if(rc){if(rc!=LIS_MAXITER&&rc!=LIS_BREAKDOWN)goto done;break;}
                for(i=0;i<=n;i++)z[i]+=delta[i];
#ifdef FEA_ARC_TESTING
                if(test_fault==ARC_FAULT_TRIAL && step==1 && !test_fired){
                    z[n]=NAN;test_fired++;
                    fprintf(stderr,"ARC_TEST_NONFINITE_TRIAL\n");
                }
#endif
            }
            if(accepted)break;
            cuts++;all_cuts++;
            fprintf(stderr,"ARC_REJECT step=%d ds=%.12g accepted_u=%.12g accepted_lambda=%.12g\n",step,used,old[0],old[n]);
            if(used<=c->min_ds*(1+1e-12)||cuts>=20){rc=LIS_MAXITER;goto done;}
            ds=fmax(c->min_ds,0.5*used);
        }
        /* The analytical branch is a test oracle only, never used in
         * computing predictor/corrector updates. */
        oracle=0;min_u=max_u=z[0];
        if(c->truss<3){
            oracle=fabs(z[n]-load_curve(c,z[0]));
            for(i=1;i<n;i++)oracle=fmax(oracle,fabs(z[i]-z[0]));
        }
        for(i=1;i<n;i++){min_u=fmin(min_u,z[i]);max_u=fmax(max_u,z[i]);}
        if(array_model(c)){
            element=element_certificate(c,z,f);
            fd=tangent_certificate(w.A,c,z,f,rhs,delta,orient);
            if(!isfinite(element)||element>1e-8||!isfinite(fd)||fd>1e-7){rc=LIS_MAXITER;goto done;}
            TRY(lis_matrix_mark_values_changed(w.A));
        }
        arc=sqrt(dot(inc,inc,c));
        if(!isfinite(oracle)||oracle>1e-8||!isfinite(arc)||arc<=0){rc=LIS_MAXITER;goto done;}
        printf("arc-length,%s,%s,%d,%.17g,%.17g,%.17g,%.17g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%d,%lld,%.12g,%.9g,%s,%lld,%lld,%.9g,%.12g,%.12g,%.17g,%.17g,%d,%d\n",
            network(c)?"truss-array-network":c->truss==3?"truss-array-imperfect":c->truss==2?"truss-array":c->truss?"shallow-truss":"softening",
            c->plane?"plane":"spherical",step,z[0],z[n],used,arc,eq,gres,oracle,projection,t[n],cor,cuts,iterations,worst,lis_wtime()-st,
            c->precon?"arrowhead":"none",w.calls,w.applications,w.pc_time,fd,element,min_u,max_u,n+1,(int)w.A->nnz);
        /* Publish only now; failed attempts leave old and orient unchanged. */
        for(i=0;i<=n;i++){old[i]=z[i];orient[i]=inc[i]/arc;}
        ds=cor<=3?fmin(c->max_ds,used*1.25):cor>=7?fmax(c->min_ds,used*0.7):used;
    }
    fprintf(stderr,"ARC_COMPLETE steps=%d tangent_load_sign_changes=%d cutbacks=%lld PASS\n",c->steps,folds,all_cuts);
    rc=LIS_SUCCESS;
done:
    close_work(&w);free(mem);return rc;
}
static int integer(const char *s,int lo,int hi,int *out)
{
    char *end;long v;errno=0;v=strtol(s,&end,10);if(errno||end==s||*end||v<lo||v>hi)return 0;*out=(int)v;return 1;
}
static int number(const char *s,double lo,double hi,double *out)
{
    char *end;double v;errno=0;v=strtod(s,&end);if(errno||end==s||*end||!isfinite(v)||v<lo||v>hi)return 0;*out=v;return 1;
}
int main(int argc,char **argv)
{
    struct config c={16,18,500,12,0,0,0,0,0,0.10,0.0005,0.15,1.0};
    int i,ac=1;char *av[]={argv[0],NULL},**args=av;LIS_INT rc;
    if(sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8)return 77;
    if(argc==2&&!strcmp(argv[1],"--list")){puts("arc-length");return 0;}
    if(argc<2||strcmp(argv[1],"arc-length"))goto usage;
    for(i=2;i<argc;i++){
        if(!strcmp(argv[i],"--diagnose-prefix")){c.diagnose=1;continue;}
        if(!strcmp(argv[i],"--start-fold")){c.start_fold=1;continue;}
        if(i+1>=argc)goto usage;
        if(!strcmp(argv[i],"--size")){if(!integer(argv[++i],4,32768,&c.n))goto usage;}
        else if(!strcmp(argv[i],"--steps")){if(!integer(argv[++i],1,200,&c.steps))goto usage;}
        else if(!strcmp(argv[i],"--maxiter")){if(!integer(argv[++i],1,10000,&c.maxiter))goto usage;}
        else if(!strcmp(argv[i],"--corrector-max")){if(!integer(argv[++i],1,30,&c.correctors))goto usage;}
        else if(!strcmp(argv[i],"--ds")){if(!number(argv[++i],1e-6,1,&c.ds))goto usage;}
        else if(!strcmp(argv[i],"--min-ds")){if(!number(argv[++i],1e-6,1,&c.min_ds))goto usage;}
        else if(!strcmp(argv[i],"--max-ds")){if(!number(argv[++i],1e-6,1,&c.max_ds))goto usage;}
        else if(!strcmp(argv[i],"--alpha")){if(!number(argv[++i],0.05,10,&c.alpha))goto usage;}
        else if(!strcmp(argv[i],"--model")){
            ++i;if(!strcmp(argv[i],"shallow-truss"))c.truss=1;
            else if(!strcmp(argv[i],"truss-array"))c.truss=2;
            else if(!strcmp(argv[i],"truss-array-imperfect"))c.truss=3;
            else if(!strcmp(argv[i],"truss-array-network"))c.truss=4;
            else if(!strcmp(argv[i],"softening"))c.truss=0;else goto usage;
        }
        else if(!strcmp(argv[i],"--precon")){
            ++i;if(!strcmp(argv[i],"arrowhead"))c.precon=1;
            else if(!strcmp(argv[i],"none"))c.precon=0;else goto usage;
        }
        else if(!strcmp(argv[i],"--constraint")){
            ++i;if(!strcmp(argv[i],"plane"))c.plane=1;
            else if(!strcmp(argv[i],"spherical"))c.plane=0;else goto usage;
        }else goto usage;
    }
    if(c.min_ds>c.ds||c.ds>c.max_ds||(!array_model(&c)&&c.n>512)||(c.truss>=3&&c.start_fold))goto usage;
    if((array_model(&c)||c.precon)&&LDBL_MANT_DIG<64){
        fprintf(stderr,"ARC_UNSUPPORTED: array/arrowhead requires LDBL_MANT_DIG >= 64\n");return 77;
    }
    if(c.diagnose&&!array_model(&c))goto usage;
    if(lis_initialize(&ac,&args))return 2;
    rc=run(&c);lis_finalize();
    if(rc)fprintf(stderr,"ARC_FAILED code=%d\n",(int)rc);
    return rc==LIS_SUCCESS?0:(rc==LIS_MAXITER||rc==LIS_BREAKDOWN)?10:2;
usage:
    fprintf(stderr,"usage: %s arc-length [--model softening|shallow-truss|truss-array|truss-array-imperfect|truss-array-network] [--precon none|arrowhead] [--constraint spherical|plane] [--size N] [--steps N] [--ds X] [--min-ds X] [--max-ds X] [--alpha X] [--corrector-max N] [--maxiter N] [--start-fold] [--diagnose-prefix]\n",argv[0]);
    return 2;
}
#else
int main(void){return 77;}
#endif
