/* Optional serial benchmark for doc/mfamg-smoothed-aggregation.md.
 * Clamped cylindrical panel, one HEX8 through the thickness, E=1, nu=.3.
 * Compile and link as for testmfamgsmoothed.c. */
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
#include "lis_nullspace_candidates.h"


#if defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE) || defined(_LONG__LONG)
int main(void) { puts("SKIP: real FP64 with 32-bit indices only");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)

#include <time.h>
static int panel(int curved,int refresh)
{
    enum { NX=32, NY=16, NZ=1 };
    const double hz=.25,R=48,gp=.577350269189626,origin[3]={0};
    LIS_AMG_BASIS_DIAGNOSTICS diag;
    int el;
    int nn=(NX+1)*(NY+1)*(NZ+1),n=3*nn,g,a,b,i,j,k,q,ok=0,step;
    double ke[24][24]={{0}},*full=calloc((size_t)n*81,sizeof(double));
    LIS_INT *ptr=NULL,*idx=NULL,nnz=0,iter,status;
    LIS_SCALAR *val=NULL;
    LIS_MATRIX A=NULL;
    LIS_VECTOR b1=NULL,x=NULL;
    LIS_SOLVER s=NULL;
    double *xyz=NULL;
    int64_t *eq=NULL;
    int32_t *cls=NULL;
    LIS_INT *pair=NULL;

    double *normal=malloc(3*nn*sizeof(double)),*offset=malloc(nn*sizeof(double));
    xyz=malloc(3*nn*sizeof(*xyz));
    CHECK(full && normal && offset && xyz);
#define NODE(i,j,k) ((i)*(NY+1)*(NZ+1)+(j)*(NZ+1)+(k))
    for(i=0;i<=NX;i++)for(j=0;j<=NY;j++)for(k=0;k<=NZ;k++){
        int node=NODE(i,j,k);
        double t=(i-NX*.5)/R;
        offset[node]=(k-.5)*hz;
        normal[3*node]=sin(t);normal[3*node+1]=0;normal[3*node+2]=cos(t);
        xyz[3*node]=(R+offset[node])*sin(t);
        xyz[3*node+1]=j-NY*.5;
        xyz[3*node+2]=(R+offset[node])*cos(t)-R;
    }
    /* Elements along the axis share the same Jacobian. Integrate once
     * per angular segment at the eight Gauss points. */
    for(el=0;el<NX;++el) {
        memset(ke,0,sizeof(ke));
        for(g=0;g<8;++g) {
            const double lame=0.3/(1.3*0.4),mu=1/2.6;
            double d[8][3],J[3][3]={{0}},der[8][3],vol=0;
            for(a=0;a<8;++a)for(i=0;i<3;i++){
                int node=NODE(el+(a&1),(a>>1&1),(a>>2&1));
                der[a][i]=(a>>i&1?1:-1)*.125;
                for(j=0;j<3;++j) if(j!=i) der[a][i]*=1+(a>>j&1?1:-1)*(g>>j&1?gp:-gp);
                for(j=0;j<3;j++)J[i][j]+=der[a][i]*xyz[3*node+j];
            }
            for(i=0;i<3;i++)vol+=J[0][i]*(J[1][(i+1)%3]*J[2][(i+2)%3]-J[1][(i+2)%3]*J[2][(i+1)%3]);
            CHECK(vol>0);
            for(a=0;a<8;a++)for(i=0;i<3;i++){
                d[a][i]=0;
                for(j=0;j<3;j++)d[a][i]+=der[a][j]*(J[(j+1)%3][(i+1)%3]*J[(j+2)%3][(i+2)%3]-J[(j+1)%3][(i+2)%3]*J[(j+2)%3][(i+1)%3])/vol;
            }
            for(a=0;a<8;++a) for(b=0;b<8;++b) for(i=0;i<3;++i) for(j=0;j<3;++j) {
                double v=lame*d[a][i]*d[b][j]+mu*d[a][j]*d[b][i];
                if(i==j) for(k=0;k<3;++k) v+=mu*d[a][k]*d[b][k];
                ke[3*a+i][3*b+j]+=v*vol;
            }
        }
        i=el;
        for(j=0;j<NY;++j) for(k=0;k<NZ;++k)
            for(a=0;a<8;++a) for(b=0;b<8;++b) {
                int row=NODE(i+(a&1),j+(a>>1&1),k+(a>>2&1)),p,r;
                int slot=((b&1)-(a&1)+1)*9+((b>>1&1)-(a>>1&1)+1)*3+(b>>2&1)-(a>>2&1)+1;
                for(p=0;p<3;++p) for(r=0;r<3;++r) full[((size_t)row*3+p)*81+slot*3+r]+=ke[3*a+p][3*b+r];
            }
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
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i cg -p mfamg -mfamg_block_size 6 -mfamg_smoothed_aggregation 2 "
                                 "-tol 1e-5 -maxiter 500 -projected_maxiter 0",s));
    eq=malloc(n*sizeof(*eq));cls=malloc(n*sizeof(*cls));pair=malloc(n*sizeof(*pair));
    CHECK(eq && cls && pair);
    for(i=0;i<n;++i){
        eq[i]=i/3;
        cls[i]=i/3<2*(NY+1)?LIS_AMG_DOF_EXCLUDED:i%3;
        pair[i]=i/6;
        b1->value[i]=cls[i]==LIS_AMG_DOF_TZ;
    }
    if(curved) {
        CHECK(!lis_solver_prepare_amg_curved_shell_basis(A,s,nn,xyz,eq,cls,normal,
                                                         offset,origin,1e-10,&diag));
    } else {
        CHECK(!lis_solver_prepare_amg_rigid_body_basis(A,s,nn,xyz,eq,cls,origin,1e-10,&diag));
    }
    CHECK(!lis_solver_set_mfamg_node_map(s,n,pair));
    CHECK(!lis_solver_set_option(refresh==2?"-mfamg_sa_refresh 2":"-mfamg_sa_refresh 1",s));
    for(step=0;step<4;++step) {
        double r=0,bn=0;
        lis_vector_set_all(0.,x);
        clock_t tick=clock();CHECK(!lis_solve_sequence(A,b1,x,s));
        lis_solver_get_iter(s,&iter);lis_solver_get_status(s,&status);
        double ms=(clock()-tick)*1000./CLOCKS_PER_SEC;

        for(i=0;i<n;++i) {
            double t=b1->value[i];
            for(q=A->ptr[i];q<A->ptr[i+1];++q) t-=A->value[q]*x->value[A->index[q]];
            r=hypot(r,t);bn=hypot(bn,b1->value[i]);
        }
        printf("%d %d %d %d %d %.5g %.3f\n",(int)diag.accepted_count,refresh,
               step,(int)status,(int)iter,r/bn,ms);
        CHECK(!status && r<=1e-5*bn);
        if(step && refresh==2)CHECK(lis_precon_mfamg_sa_local_rows(s->sequence_precon)==1);
        /* Increase a single transverse spring at the free edge. */
        i=3*NODE(NX,NY/2,1)+2;
        for(q=A->ptr[i];q<A->ptr[i+1];++q)if(A->index[q]==i)A->value[q]+=1e-5;
        CHECK(!lis_matrix_mark_values_changed(A));
    }
#undef NODE
    ok=1;
done:
    if(s) lis_solver_destroy(s);
    if(b1) lis_vector_destroy(b1);
    if(x) lis_vector_destroy(x);
    if(A) lis_matrix_destroy(A);
    free(normal);free(offset);free(xyz);free(eq);free(cls);free(pair);free(full);
    return ok;
}

int main(int argc,char **argv)
{
    int run,k,ok=1;
    lis_initialize(&argc,&argv);
    puts("modes refresh step status iterations relative_residual cpu_ms");
    for(run=0;run<5;run++)for(k=0;k<2;k++){
        int refresh=1+(run+k)%2;
        ok&=panel(run%2,refresh);
        ok&=panel(1-run%2,refresh);
    }
    lis_finalize();
    return !ok;
}
#endif
