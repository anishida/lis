/* Native block and inverse pencil regression fixtures. */
#define _POSIX_C_SOURCE 200809L
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "lis_esolver.h"
#include "lis_solver.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
static int block_spmm_sequence(void)
{
    enum { N=7,MAX=32 };
    LIS_MATRIX A=NULL;LIS_VECTOR X[MAX]={0},Y[MAX]={0},alias[2];
    const int widths[]={2,3,4,5,16,32,5};
    int i,j,k,t,rc=1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    for(i=0;i<N;++i) {
        if(i==2)continue;
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,2.+.1*i,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+3)%N,-.7,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+1)%N,.4,A))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A))goto done;
    for(j=0;j<MAX;++j)
        if(lis_vector_duplicate(A,&X[j]) || lis_vector_duplicate(A,&Y[j]))goto done;
    for(t=0;t<(int)(sizeof(widths)/sizeof(widths[0]));++t) {
        int w=widths[t];
        if(t==6) {
            A->value[0]+=.125;
            if(lis_matrix_mark_values_changed(A))goto done;
        }
        for(j=0;j<w;++j)for(i=0;i<N;++i) {
            X[j]->value[i]=j==1?X[0]->value[i]:sin(.2*(i+1)*(j+1)+.1*t);
            Y[j]->value[i]=123.;
        }
        if(lis_matvec_block(A,w,X,Y))goto done;
        for(j=0;j<w;++j)for(i=0;i<N;++i) {
            double want=0.;
            for(k=A->ptr[i];k<A->ptr[i+1];++k)want+=A->value[k]*X[j]->value[A->index[k]];
            if(!isfinite(Y[j]->value[i]) || fabs(Y[j]->value[i]-want)>1e-12*fmax(1.,fabs(want)))goto done;
        }
        printf("BLOCK_SPMM rhs=%d PASS\n",w);
    }
    /* Duplicated output aliases must use original sequential semantics.
     * With two different inputs the second scalar result must win. */
    X[1]->value[0]+=.3;alias[0]=alias[1]=Y[0];
    if(lis_matvec_block(A,2,X,alias))goto done;
    for(i=0;i<N;++i) {
        double want=0.;
        for(k=A->ptr[i];k<A->ptr[i+1];++k)want+=A->value[k]*X[1]->value[A->index[k]];
        if(fabs(Y[0]->value[i]-want)>1e-12*fmax(1.,fabs(want)))goto done;
    }
    puts("BLOCK_SPMM alias fallback PASS");rc=0;
done:
    for(j=0;j<MAX;++j){if(X[j])lis_vector_destroy(X[j]);if(Y[j])lis_vector_destroy(Y[j]);}
    if(A)lis_matrix_destroy(A);return rc;
}
/* Full-space projected generalized eigenproblem witness. The metric is
 * positive diagonal; signed G is never used as an SPD metric. Products
 * go through the native B-Gram API; physical pencil checks use CPU data. */
static int pencil_sequence(void)
{
    enum { N=6 };
    const double frequency[N]={2.,3.,5.,8.,12.,16.};
    const double reciprocal[N]={.5,-.4,.25,-.2,.125,.0625};
    LIS_MATRIX K=NULL,B=NULL;
    LIS_VECTOR V[N]={0},W[N]={0},R[N]={0};
    double metric[N],Q[N*N],a[N*N],g[N*N],kmat[N*N],bmat[N*N];
    double eval[N],evec[N*N],err,maxres,maxorth;
    int i,j,k,mode,rc=1,used[N],positive;
    LIS_INT sweeps;
    for(mode=0;mode<2;++mode) {
        const double *spectrum=mode?reciprocal:frequency;
        memset(Q,0,sizeof(Q));memset(used,0,sizeof(used));positive=0;
        for(i=0;i<N;i+=2) {
            Q[i*N+i]=Q[(i+1)*N+i+1]=.8;
            Q[i*N+i+1]=-.6;Q[(i+1)*N+i]=.6;
        }
        for(i=0;i<N;++i)metric[i]=1.+.25*i;
        for(i=0;i<N;++i)for(j=0;j<N;++j) {
            double q=0.;
            for(k=0;k<N;++k)q+=Q[i*N+k]*spectrum[k]*Q[j*N+k];
            q*=sqrt(metric[i])*sqrt(metric[j]);
            kmat[i*N+j]=mode?(i==j?metric[i]:0.):q;
            bmat[i*N+j]=mode?q:(i==j?metric[i]:0.);
        }
        if(lis_matrix_create(LIS_COMM_WORLD,&K) || lis_matrix_create(LIS_COMM_WORLD,&B) ||
           lis_matrix_set_size(K,0,N) || lis_matrix_set_size(B,0,N))goto done;
        for(i=0;i<N;++i)for(j=0;j<N;++j) {
            if(kmat[i*N+j] && lis_matrix_set_value(LIS_INS_VALUE,i,j,kmat[i*N+j],K))goto done;
            if(bmat[i*N+j] && lis_matrix_set_value(LIS_INS_VALUE,i,j,bmat[i*N+j],B))goto done;
        }
        if(lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_set_type(B,LIS_MATRIX_CSR) ||
           lis_matrix_assemble(K) || lis_matrix_assemble(B))goto done;
        for(j=0;j<N;++j) {
            if(lis_vector_duplicate(K,&V[j]) || lis_vector_duplicate(K,&W[j]) ||
               lis_vector_duplicate(K,&R[j]))goto done;
            for(i=0;i<N;++i)V[j]->value[i]=i==j?1./sqrt(metric[i]):0.;
        }
        if(lis_eigen_block_bgram(mode?K:B,N,V,N,V,W,g) ||
           lis_eigen_block_bgram(mode?B:K,N,V,N,V,W,a))goto done;
        for(i=0;i<N;++i)for(j=0;j<N;++j)
            if(!isfinite(g[i*N+j]) || fabs(g[i*N+j]-(i==j?1.:0.))>1e-12 ||
               !isfinite(a[i*N+j]) || fabs(a[i*N+j]-a[j*N+i])>1e-12)goto done;
        if(lis_eigen_projected_solve(N,a,eval,evec,&sweeps,&err) ||
           lis_eigen_ritz_reconstruct(N,V,N,evec,N,R))goto done;
        maxres=maxorth=0.;
        for(j=0;j<N;++j) {
            int best=-1;
            double lambda=mode?1./eval[j]:eval[j],rn=0.,kn=0.,bn=0.;
            if(!isfinite(lambda))goto done;
            for(k=0;k<N;++k)if(!used[k] && fabs(eval[j]-spectrum[k])<1e-10){best=k;break;}
            if(best<0)goto done;
            used[best]=1;if(lambda>0.)++positive;
            for(i=0;i<N;++i) {
                double kv=0.,bv=0.;
                for(k=0;k<N;++k){kv+=kmat[i*N+k]*R[j]->value[k];bv+=bmat[i*N+k]*R[j]->value[k];}
                rn=hypot(rn,kv-lambda*bv);kn=hypot(kn,kv);bn=hypot(bn,bv);
            }
            if(!(kn+fabs(lambda)*bn>0.))goto done;
            rn/=kn+fabs(lambda)*bn;
            if(!isfinite(rn) || rn>1e-11)goto done;
            if(rn>maxres)maxres=rn;
            for(k=0;k<=j;++k) {
                double dot=0.;
                for(i=0;i<N;++i)dot+=metric[i]*R[j]->value[i]*R[k]->value[i];
                dot=fabs(dot-(j==k?1.:0.));
                if(!isfinite(dot) || dot>1e-11)goto done;
                if(dot>maxorth)maxorth=dot;
            }
        }
        if(positive!=(mode?4:N))goto done;
        printf("BLOCK_PENCIL kind=%s positive=%d residual=%.17g orth=%.17g PASS\n",
            mode?"buckling":"frequency",positive,maxres,maxorth);
        for(j=0;j<N;++j){lis_vector_destroy(V[j]);V[j]=NULL;lis_vector_destroy(W[j]);W[j]=NULL;lis_vector_destroy(R[j]);R[j]=NULL;}
        lis_matrix_destroy(K);K=NULL;lis_matrix_destroy(B);B=NULL;
    }
    rc=0;
done:
    for(j=0;j<N;++j){if(V[j])lis_vector_destroy(V[j]);if(W[j])lis_vector_destroy(W[j]);if(R[j])lis_vector_destroy(R[j]);}
    if(K)lis_matrix_destroy(K);if(B)lis_matrix_destroy(B);return rc;
}
/* Partial-space iterative pencil, not a full-space projection. K is
 * positive, B symmetric (signed for buckling); known separated leading
 * reciprocal eigenvalues. Independent physical residual and failure
 * publication guard for a one-cycle insufficient budget. */
static int iterative_pencil_sequence(void)
{
    enum {N=32,WIDTH=4,WANTED=2};
    LIS_MATRIX K=NULL,B=NULL;
    LIS_VECTOR V[WIDTH]={0},R[WANTED]={0};
    double metric[N],mu[N],lambda[WANTED],rel[WANTED],maxres,kn,bn,rn,kv,bv,dot;
    LIS_INT i,j,p,mode,steps=-1,rc=1,err;
    for(mode=0;mode<2;++mode){
        for(i=0;i<N;++i){
            metric[i]=1.+.025*i;
            mu[i]=i==0?.95:i==1?.75:i==2?.27:.1+.003*i;
            if(mode && i>=4 && i%3==0)mu[i]=-.4-.001*i;
        }
        if(lis_matrix_create(LIS_COMM_WORLD,&K) || lis_matrix_create(LIS_COMM_WORLD,&B) ||
           lis_matrix_set_size(K,0,N) || lis_matrix_set_size(B,0,N))goto done;
        for(i=0;i<N;++i){
            int mate=i^1,lo=i&~1;
            double v=metric[i]*(i%2?.36*mu[lo]+.64*mu[lo+1]:.64*mu[lo]+.36*mu[lo+1]);
            double off=.48*(mu[lo]-mu[lo+1])*sqrt(metric[lo]*metric[lo+1]);
            if(lis_matrix_set_value(LIS_INS_VALUE,i,i,metric[i],K))goto done;
            /* Preserve canonical ascending columns: odd rows have
             * their off-diagonal entry before the diagonal. */
            if(lis_matrix_set_value(LIS_INS_VALUE,i,mate<i?mate:i,mate<i?off:v,B) ||
               lis_matrix_set_value(LIS_INS_VALUE,i,mate<i?i:mate,mate<i?v:off,B))goto done;
        }
        if(lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_set_type(B,LIS_MATRIX_CSR) ||
           lis_matrix_assemble(K) || lis_matrix_assemble(B))goto done;
        for(j=0;j<WIDTH;++j){
            if(lis_vector_duplicate(K,&V[j]))goto done;
            for(i=0;i<N;++i)V[j]->value[i]=sin(.17*(i+1)*(j+1))+.1*cos(.31*(i+2)*(j+2));
        }
        for(j=0;j<WANTED;++j){
            if(lis_vector_duplicate(K,&R[j]) || lis_vector_set_all(17.,R[j]))goto done;
            lambda[j]=rel[j]=-7.;
        }
        steps=-1;
        err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,mode?.6:0.,
            1e-8,1,128,24,1e-12,&steps);
        if(err!=LIS_MAXITER || steps!=-1){
            fprintf(stderr,"ITERATIVE_PENCIL insufficient budget mode=%d status=%d steps=%d\n",(int)mode,(int)err,(int)steps);
            goto done;
        }
        for(j=0;j<WANTED;++j){
            if(lambda[j]!=-7. || rel[j]!=-7.)goto done;
            for(i=0;i<N;++i)if(R[j]->value[i]!=17.)goto done;
        }
        err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,mode?.6:0.,
            1e-8,128,128,24,1e-12,&steps);
        if(err || steps<=1){
            fprintf(stderr,"ITERATIVE_PENCIL solve mode=%d status=%d steps=%d\n",(int)mode,(int)err,(int)steps);
            goto done;
        }
        maxres=0.;
        for(j=0;j<WANTED;++j){
            if(fabs(lambda[j]-1./mu[j])>1e-7 || rel[j]>1e-8)goto done;
            rn=kn=bn=0.;
            for(i=0;i<N;++i){
                kv=metric[i]*R[j]->value[i];bv=0.;
                for(p=B->ptr[i];p<B->ptr[i+1];++p)bv+=B->value[p]*R[j]->value[B->index[p]];
                rn=hypot(rn,kv-lambda[j]*bv);kn=hypot(kn,kv);bn=hypot(bn,bv);
            }
            rn/=kn+fabs(lambda[j])*bn;
            if(!isfinite(rn) || rn>1e-8)goto done;
            if(rn>maxres)maxres=rn;
            for(p=0;p<=j;++p){
                dot=0.;for(i=0;i<N;++i)dot+=metric[i]*R[p]->value[i]*R[j]->value[i];
                if(fabs(dot-(p==j?1.:0.))>1e-8)goto done;
            }
        }
        printf("ITERATIVE_PENCIL kind=%s rows=%d width=%d wanted=%d steps=%d residual=%.17g PASS\n",
            mode?"buckling":"frequency",N,WIDTH,WANTED,(int)steps,maxres);
        for(j=0;j<WIDTH;++j){lis_vector_destroy(V[j]);V[j]=NULL;}
        for(j=0;j<WANTED;++j){lis_vector_destroy(R[j]);R[j]=NULL;}
        lis_matrix_destroy(K);K=NULL;lis_matrix_destroy(B);B=NULL;
    }
    puts("ITERATIVE_PENCIL insufficient budget preserves outputs PASS");rc=0;
done:
    for(j=0;j<WIDTH;++j)if(V[j])lis_vector_destroy(V[j]);
    for(j=0;j<WANTED;++j)if(R[j])lis_vector_destroy(R[j]);
    if(K)lis_matrix_destroy(K);if(B)lis_matrix_destroy(B);return rc;
}
/* Connected stiffness, analytic eigenpairs from Dirichlet sine modes.
 * B=I (frequency) or B=2.2I-.75K (indefinite signed buckling).
 * No full-space projection and no private eigensolver API required. */
static int iterative_pencil_connected(void)
{
    enum {N=16,WIDTH=4,WANTED=2};
    LIS_MATRIX K=NULL,B=NULL;
    LIS_VECTOR V[WIDTH]={0},R[WANTED]={0};
    double lambda[WANTED],rel[WANTED],expected,pi=acos(-1.),maxres,kn,bn,rn,kv,bv,dot;
    LIS_INT i,j,k,mode,steps=-1,rc=1,err;
    for(mode=0;mode<2;++mode){
        if(lis_matrix_create(LIS_COMM_WORLD,&K) || lis_matrix_create(LIS_COMM_WORLD,&B) ||
           lis_matrix_set_size(K,0,N) || lis_matrix_set_size(B,0,N))goto done;
        for(i=0;i<N;++i){
            for(k=i>0?i-1:i;k<=i+1 && k<N;++k){
                double a=k==i?4.:-1.;
                if(lis_matrix_set_value(LIS_INS_VALUE,i,k,a,K))goto done;
                if((mode || i==k) && lis_matrix_set_value(LIS_INS_VALUE,i,k,
                   mode?((i==k?2.2:0.)-.75*a):1.,B))goto done;
            }
        }
        if(lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_set_type(B,LIS_MATRIX_CSR) ||
           lis_matrix_assemble(K) || lis_matrix_assemble(B))goto done;
        for(j=0;j<WIDTH;++j){
            if(lis_vector_duplicate(K,&V[j]))goto done;
            for(i=0;i<N;++i){
                double theta=pi*(i+1)/(N+1);
                V[j]->value[i]=sin((j+1)*theta)+.3*sin((j+6)*theta)+.15*sin(12*theta);
            }
        }
        for(j=0;j<WANTED;++j){
            if(lis_vector_duplicate(K,&R[j]) || lis_vector_set_all(17.,R[j]))goto done;
            lambda[j]=rel[j]=-7.;
        }
        steps=-1;
        if(lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,lambda,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps)!=LIS_ERR_ILL_ARG)goto done;
        if(lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,R[0]->value,rel,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps)!=LIS_ERR_ILL_ARG)goto done;
        if(lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,K->value,rel,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps)!=LIS_ERR_ILL_ARG)goto done;
        {double save=V[0]->value[0];V[0]->value[0]=NAN;
         err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps);V[0]->value[0]=save;
         if(err!=LIS_ERR_ILL_ARG)goto done;}
        /* Strict symmetry is intentional: reject even a one-ULP mismatch
         * without quietly replacing the original pencil by another one. */
        {LIS_INT pos=K->ptr[0]+1;double save=K->value[pos];
         if(K->index[pos]!=1)goto done;
         K->value[pos]=nextafter(save,0.);
         err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps);K->value[pos]=save;
         if(err!=LIS_ERR_ILL_ARG)goto done;}
        if(steps!=-1)goto done;
        for(j=0;j<WANTED;++j){
            if(lambda[j]!=-7. || rel[j]!=-7.)goto done;
            for(i=0;i<N;++i)if(R[j]->value[i]!=17.)goto done;
        }
        err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps);
        if(err || steps<=1){fprintf(stderr,"CONNECTED_PENCIL mode=%d status=%d steps=%d\n",(int)mode,(int)err,(int)steps);goto done;}
        maxres=0.;
        for(j=0;j<WANTED;++j){
            expected=4.-2.*cos(pi*(j+1)/(N+1));
            if(mode)expected/=2.2-.75*expected;
            if(fabs(lambda[j]-expected)>1e-6 || rel[j]>1e-8)goto done;
            rn=kn=bn=0.;
            for(i=0;i<N;++i){
                kv=bv=0.;
                for(k=K->ptr[i];k<K->ptr[i+1];++k)kv+=K->value[k]*R[j]->value[K->index[k]];
                for(k=B->ptr[i];k<B->ptr[i+1];++k)bv+=B->value[k]*R[j]->value[B->index[k]];
                rn=hypot(rn,kv-lambda[j]*bv);kn=hypot(kn,kv);bn=hypot(bn,bv);
            }
            rn/=kn+fabs(lambda[j])*bn;
            if(!isfinite(rn) || rn>1e-8)goto done;
            maxres=fmax(maxres,rn);
            for(k=0;k<=j;++k){
                dot=0.;
                for(i=0;i<N;++i){
                    kv=4.*R[j]->value[i];
                    if(i>0)kv-=R[j]->value[i-1];
                    if(i+1<N)kv-=R[j]->value[i+1];
                    dot+=R[k]->value[i]*kv;
                }
                if(fabs(dot-(k==j?1.:0.))>1e-8)goto done;
            }
        }
        printf("CONNECTED_PENCIL kind=%s rows=%d width=%d wanted=%d steps=%d residual=%.17g PASS\n",
            mode?"buckling":"frequency",N,WIDTH,WANTED,(int)steps,maxres);
        for(j=0;j<WIDTH;++j){lis_vector_destroy(V[j]);V[j]=NULL;}
        for(j=0;j<WANTED;++j){lis_vector_destroy(R[j]);R[j]=NULL;}
        lis_matrix_destroy(K);K=NULL;lis_matrix_destroy(B);B=NULL;
    }
    puts("CONNECTED_PENCIL public API alias and nonfinite guards PASS");rc=0;
done:
    for(j=0;j<WIDTH;++j)if(V[j])lis_vector_destroy(V[j]);
    for(j=0;j<WANTED;++j)if(R[j])lis_vector_destroy(R[j]);
    if(K)lis_matrix_destroy(K);if(B)lis_matrix_destroy(B);
    return rc;
}
/* Ill-conditioned diagonal pencil: K spans eight decades, B=K*mu.
 * Jacobi is exact for each inner solve; an explicit failing callback must
 * propagate its error without publishing any output. */
static LIS_INT pencil_fail_precon(LIS_INT direction,LIS_VECTOR v,LIS_VECTOR z,void *data)
{
    (void)direction;(void)v;(void)z;(*(int *)data)++;
    return LIS_BREAKDOWN;
}
static int iterative_pencil_preconditioned(void)
{
    enum {N=32,WIDTH=4,WANTED=2};
    LIS_MATRIX K=NULL,B=NULL;
    LIS_VECTOR V[WIDTH]={0},R[WANTED]={0},d=NULL;
    double lambda[WANTED]={-7.,-7.},rel[WANTED]={-7.,-7.},metric[N],mu[N];
    LIS_INT i,j,steps=-1,err,rc=1;int calls=0;
    if(lis_matrix_create(LIS_COMM_WORLD,&K) || lis_matrix_create(LIS_COMM_WORLD,&B) ||
       lis_matrix_set_size(K,0,N) || lis_matrix_set_size(B,0,N))goto done;
    for(i=0;i<N;++i){
        metric[i]=pow(10.,8.*i/(N-1));
        mu[i]=i==0?.95:i==1?.75:.15+.002*i;
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,metric[i],K) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,i,metric[i]*mu[i],B))goto done;
    }
    if(lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_set_type(B,LIS_MATRIX_CSR) ||
       lis_matrix_assemble(K) || lis_matrix_assemble(B) || lis_vector_duplicate(K,&d))goto done;
    for(i=0;i<N;++i)d->value[i]=1./metric[i];
    for(j=0;j<WIDTH;++j){
        if(lis_vector_duplicate(K,&V[j]))goto done;
        for(i=0;i<N;++i)V[j]->value[i]=(sin(.17*(i+1)*(j+1))+.1*cos(.31*(i+2)*(j+2)))/sqrt(metric[i]);
    }
    for(j=0;j<WANTED;++j)if(lis_vector_duplicate(K,&R[j]) || lis_vector_set_all(17.,R[j]))goto done;
    /* Same tight inner budget without preconditioning must not publish. */
    err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,0.,
        1e-8,128,8,8,1e-12,&steps);
    if(err!=LIS_MAXITER || steps!=-1){fprintf(stderr,"PRECONDITIONED_PENCIL baseline status=%d\n",(int)err);goto done;}
    for(j=0;j<WANTED;++j){
        if(lambda[j]!=-7. || rel[j]!=-7.)goto done;
        for(i=0;i<N;++i)if(R[j]->value[i]!=17.)goto done;
    }
    err=lis_eigen_block_inverse_pencil_ex(K,B,WIDTH,WANTED,V,R,lambda,rel,0.,
        1e-8,128,8,8,1e-12,pencil_fail_precon,&calls,&steps);
    if(err!=LIS_BREAKDOWN || calls!=1 || steps!=-1)goto done;
    for(j=0;j<WANTED;++j){
        if(lambda[j]!=-7. || rel[j]!=-7.)goto done;
        for(i=0;i<N;++i)if(R[j]->value[i]!=17.)goto done;
    }
    err=lis_eigen_block_inverse_pencil_ex(K,B,WIDTH,WANTED,V,R,lambda,rel,0.,
        1e-8,128,8,8,1e-12,lis_bfg_diag_precon,d,&steps);
    if(err || steps<=1){fprintf(stderr,"PRECONDITIONED_PENCIL status=%d steps=%d\n",(int)err,(int)steps);goto done;}
    for(j=0;j<WANTED;++j){
        double rn=0.,kn=0.,bn=0.;
        if(fabs(lambda[j]-1./mu[j])>1e-7 || !isfinite(rel[j]) || rel[j]>1e-8)goto done;
        for(i=0;i<N;++i){double kv=metric[i]*R[j]->value[i],bv=metric[i]*mu[i]*R[j]->value[i];
            rn=hypot(rn,kv-lambda[j]*bv);kn=hypot(kn,kv);bn=hypot(bn,bv);}
        if(!isfinite(rn) || rn/(kn+fabs(lambda[j])*bn)>1e-8)goto done;
    }
    puts("PRECONDITIONED_PENCIL scaled K, eight inner directions, callback failure rollback PASS");rc=0;
done:
    for(j=0;j<WIDTH;++j)if(V[j])lis_vector_destroy(V[j]);
    for(j=0;j<WANTED;++j)if(R[j])lis_vector_destroy(R[j]);
    if(d)lis_vector_destroy(d);if(K)lis_matrix_destroy(K);if(B)lis_matrix_destroy(B);
    return rc;
}
/* A full-rank start dominated by negative reciprocal modes must not
 * prevent the shifted iteration from finding its positive modes. */
static int iterative_pencil_negative_start(void)
{
    enum {N=4,WIDTH=2,WANTED=2};
    const double mu[N]={2.,1.,-3.,-2.};
    LIS_MATRIX K=NULL,B=NULL;
    LIS_VECTOR V[WIDTH]={0},R[WANTED]={0};
    double lambda[WANTED]={-7.,-7.},rel[WANTED]={-7.,-7.},maxres=0.;
    LIS_INT i,j,steps=-1,err,rc=1;
    if(lis_matrix_create(LIS_COMM_WORLD,&K) || lis_matrix_create(LIS_COMM_WORLD,&B) ||
       lis_matrix_set_size(K,0,N) || lis_matrix_set_size(B,0,N))goto done;
    for(i=0;i<N;++i)if(lis_matrix_set_value(LIS_INS_VALUE,i,i,1.,K) ||
        lis_matrix_set_value(LIS_INS_VALUE,i,i,mu[i],B))goto done;
    if(lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_set_type(B,LIS_MATRIX_CSR) ||
       lis_matrix_assemble(K) || lis_matrix_assemble(B))goto done;
    for(j=0;j<WIDTH;++j){
        if(lis_vector_duplicate(K,&V[j]) || lis_vector_duplicate(K,&R[j]) ||
           lis_vector_set_all(0.,V[j]) || lis_vector_set_all(17.,R[j]))goto done;
        V[j]->value[j]=.05;V[j]->value[j+2]=1.;
    }
    /* Both initial Rayleigh quotients are negative. Exhausting the
     * outer budget in this state must leave every output untouched. */
    err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,4.,
        1e-8,2,16,8,1e-12,&steps);
    if(err!=LIS_BREAKDOWN || steps!=-1)goto done;
    for(j=0;j<WANTED;++j){
        if(lambda[j]!=-7. || rel[j]!=-7.)goto done;
        for(i=0;i<N;++i)if(R[j]->value[i]!=17.)goto done;
    }
    err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,4.,
        1e-8,64,16,8,1e-12,&steps);
    if(err || steps<=2){fprintf(stderr,"NEGATIVE_START_PENCIL status=%d steps=%d\n",(int)err,(int)steps);goto done;}
    for(j=0;j<WANTED;++j){
        double rn=0.,kn=0.,bn=0.;
        if(fabs(lambda[j]-1./mu[j])>1e-7 || !isfinite(rel[j]) || rel[j]>1e-8)goto done;
        for(i=0;i<N;++i){double kv=R[j]->value[i],bv=mu[i]*kv;
            rn=hypot(rn,kv-lambda[j]*bv);kn=hypot(kn,kv);bn=hypot(bn,bv);}
        rn/=kn+fabs(lambda[j])*bn;
        if(!isfinite(rn) || rn>1e-8)goto done;
        maxres=fmax(maxres,rn);
    }
    printf("NEGATIVE_START_PENCIL steps=%d residual=%.17g PASS\n",(int)steps,maxres);rc=0;
done:
    for(j=0;j<WIDTH;++j){if(V[j])lis_vector_destroy(V[j]);if(R[j])lis_vector_destroy(R[j]);}
    if(K)lis_matrix_destroy(K);if(B)lis_matrix_destroy(B);return rc;
}

int main(int argc,char **argv)
{
    int rc;
    const char *mode=argc==2?argv[1]:"";
    if(lis_initialize(&argc,&argv))return 1;
    if(!strcmp(mode,"--block-spmm"))rc=block_spmm_sequence();
    else if(!strcmp(mode,"--pencil"))rc=pencil_sequence();
    else if(!strcmp(mode,"--pencil-iterative"))rc=iterative_pencil_sequence() || iterative_pencil_connected() || iterative_pencil_preconditioned() || iterative_pencil_negative_start();
    else rc=1;
    lis_finalize();return rc;
}
