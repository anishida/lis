#include "lis_condense_core.h"
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int tests=0,errors=0;
#define CHECK(x) do{tests++;if(!(x)){fprintf(stderr,"FAIL %s:%d: %s\n",__FILE__,__LINE__,#x);errors++;}}while(0)

static void matvec(const lis_sc_csr *a,const double *x,double *b){
    size_t i,k;
    for(i=0;i<a->n;i++){b[i]=0;for(k=a->rowptr[i];k<a->rowptr[i+1];k++)b[i]+=a->values[k]*x[a->colind[k]];}
}
static void csr_from_dense(size_t n,const double *D,lis_sc_csr *a){
    size_t i,j,k=0,nnz=0;
    for(i=0;i<n*n;i++)if(D[i]!=0.0)nnz++;
    a->n=n;a->nnz=nnz;
    size_t *rp=(size_t*)calloc(n+1,sizeof(size_t)),*ci=(size_t*)calloc(nnz+1,sizeof(size_t));
    double *v=(double*)calloc(nnz+1,sizeof(double));
    if(!rp||!ci||!v){fprintf(stderr,"OOM\n");exit(2);}
    for(i=0;i<n;i++){
        rp[i]=k;
        for(j=0;j<n;j++)if(D[i*n+j]!=0.0){ci[k]=j;v[k++]=D[i*n+j];}
    }
    rp[n]=k;
    a->rowptr=rp;a->colind=ci;a->values=v;
}
static void csr_free(lis_sc_csr *a){free((void*)a->rowptr);free((void*)a->colind);free((void*)a->values);memset(a,0,sizeof(*a));}
static double relative(const double *a,const double *b,size_t n){
    double num=0,den=0;size_t i;
    for(i=0;i<n;i++){num=hypot(num,a[i]-b[i]);den=hypot(den,b[i]);}
    return num/(den ? den:1);
}

/* Densely exercise variable-sized local blocks and interleaved DOF numbering. */
static void exercise_mixed(int nonsym, int indef){
    size_t bp[]={0,3,9,18},qd[]={1,3,6,8,10,12,14,16,18,20,22,24,26,28,30,32,34,36};
    size_t n=43,i,j,k,bl,t,phys[43],np=0;
    int isq[43]={0};
    double D[43*43]={0},x[43]={0},b[43]={0},xr[43]={0},g[43]={0},ur[43]={0},pred[43]={0},Sx[43]={0};
    lis_sc_csr a;lis_sc_plan *p=NULL;
    lis_sc_blocks bs={3,bp,qd};
    lis_sc_status st;
    for(i=0;i<18;i++)isq[qd[i]]=1;
    for(i=0;i<n;i++)if(!isq[i])phys[np++]=i;
    CHECK(np==25);
    for(i=0;i<n;i++){
        x[i]=sin((double)(i+1)*0.37);
        if(!isq[i]){
            D[i*n+i]=6.0;
            for(j=0;j<n;j++)if(!isq[j]&&j!=i&&((i+j)%7==0))
                D[i*n+j]=nonsym ? 0.02*(double)(1+i%3) : 0.05;
        }
    }
    for(bl=0;bl<3;bl++){
        size_t m=bp[bl+1]-bp[bl];
        for(i=0;i<m;i++)for(j=0;j<m;j++){
            size_t di=qd[bp[bl]+i],dj=qd[bp[bl]+j];
            D[di*n+dj]=(i==j)? ((indef&&i==0)?-3.8:3.9+(double)i*.12) : (nonsym ? (0.11+0.02*(double)i):0.11);
        }
        for(t=0;t<4;t++){
            size_t ph=phys[(bl*7+t*3)%np];
            for(k=0;k<m;k++){
                size_t q=qd[bp[bl]+k];
                /* Intentional one-sided edges: K_uq != K_qu^T. */
                D[ph*n+q]=0.04*(double)(k+t+1);
                D[q*n+ph]=nonsym ? (t%2?0.0:0.07*(double)(k+1)) : D[ph*n+q];
            }
        }
    }
    csr_from_dense(n,D,&a);
    st=lis_sc_build(&p,&a,&bs,LIS_SC_FULL,1e-13);
    CHECK(st==LIS_SC_OK);
    if(st==LIS_SC_OK){
        const lis_sc_csr *S=lis_sc_matrix(p);
        CHECK(S->n==25);
        CHECK(lis_sc_internal_dofs(p)==18);
        matvec(&a,x,b);
        st=lis_sc_rhs(p,b,g);CHECK(st==LIS_SC_OK);
        for(i=0;i<25;i++)ur[i]=x[phys[i]];
        matvec(S,ur,Sx);
        CHECK(relative(g,Sx,25)<2e-12);
        st=lis_sc_reconstruct(p,ur,b,xr);CHECK(st==LIS_SC_OK);
        CHECK(relative(xr,x,n)<2e-12);
        double rr=10;
        CHECK(lis_sc_true_residual(p,b,xr,&rr)==LIS_SC_OK);
        CHECK(rr<2e-12);
        /* Reduction preserves labels and arbitrary vectors. */
        long label[43],labred[43];double modes[2*43],mr[2*43];
        for(i=0;i<n;i++){label[i]=(long)(i%4);modes[i]=cos((double)i);modes[n+i]=sin((double)i);}
        CHECK(lis_sc_project_labels(p,label,labred)==LIS_SC_OK);
        CHECK(lis_sc_project_modes(p,2,modes,mr)==LIS_SC_OK);
        for(i=0;i<25;i++){
            CHECK(labred[i]==label[phys[i]]);
            CHECK(mr[i]==modes[phys[i]]);
            CHECK(mr[25+i]==modes[n+phys[i]]);
        }
        /* Different RHS, exactly same operator. */
        for(i=0;i<n;i++)b[i]*=3.2;
        CHECK(lis_sc_rhs(p,b,g)==LIS_SC_OK);
        for(i=0;i<25;i++)ur[i]*=3.2;
        CHECK(lis_sc_reconstruct(p,ur,b,xr)==LIS_SC_OK);
        for(i=0;i<n;i++)pred[i]=x[i]*3.2;
        CHECK(relative(xr,pred,n)<2e-12);
        lis_sc_plan *original=p;
        CHECK(lis_sc_build(&p,&a,&bs,LIS_SC_REUSE_ALL,1e-13)==LIS_SC_OK && p==original);
        ((double*)a.values)[0]+=0.25;
        CHECK(lis_sc_build(&p,&a,&bs,LIS_SC_REUSE_ALL,1e-13)==LIS_SC_PATTERN_MISMATCH && p==original);
        CHECK(lis_sc_build(&p,&a,&bs,LIS_SC_NUMERIC,1e-13)==LIS_SC_OK && p!=NULL);
        ((double*)a.values)[0]-=0.25;
    }
    lis_sc_free(p);csr_free(&a);
}

/* Regression: K_uq has a structural edge absent from K_qu. */
static void test_one_way(void){
    double D[]={4,0,2,  0,4,0,  0,3,2};
    size_t ptr[]={0,1},dof[]={2};
    lis_sc_csr A;lis_sc_plan *p=NULL;lis_sc_blocks B={1,ptr,dof};
    csr_from_dense(3,D,&A);
    CHECK(lis_sc_build(&p,&A,&B,LIS_SC_FULL,1e-14)==LIS_SC_OK);
    if(p){
        const lis_sc_csr *S=lis_sc_matrix(p);
        double u[]={1.3,2.1},full[]={1.3,2.1,0},b[3],g[2],sg[2];
        double expected[]={4,-3,0,4};
        for(size_t i=0;i<2;i++)for(size_t j=0;j<2;j++){
            int found=0;
            for(size_t k=S->rowptr[i];k<S->rowptr[i+1];k++)if(S->colind[k]==j){
                CHECK(fabs(S->values[k]-expected[2*i+j])<1e-14);found=1;break;
            }
            CHECK(found || expected[2*i+j]==0);
        }
        matvec(&A,full,b);
        CHECK(lis_sc_rhs(p,b,g)==LIS_SC_OK);
        matvec(S,u,sg); CHECK(relative(sg,g,2)<1e-13);
    }
    lis_sc_free(p);csr_free(&A);
}
static void test_atomic_errors(void){
    double D[]={4,1,0,  1,3,1,  0,1,2};
    size_t ptr[]={0,1},qd[]={2};lis_sc_csr A;
    lis_sc_blocks B={1,ptr,qd};lis_sc_plan *p=NULL;lis_sc_status st;
    csr_from_dense(3,D,&A);
    CHECK(lis_sc_build(&p,&A,&B,LIS_SC_FULL,1e-12)==LIS_SC_OK);
    lis_sc_plan *before=p;
    size_t wrong[]={9};lis_sc_blocks BAD={1,ptr,wrong};
    st=lis_sc_build(&p,&A,&BAD,LIS_SC_FULL,1e-12);
    CHECK(st==LIS_SC_BAD_MAP && p==before);
    ((double*)A.values)[A.nnz-1]=0.0;
    st=lis_sc_build(&p,&A,&B,LIS_SC_FULL,1e-12);
    /* Last diagonal is zero while q->u remains: q block singular. */
    CHECK(st==LIS_SC_SINGULAR_BLOCK && p==before);
    ((double*)A.values)[A.nnz-1]=2.0;
    lis_sc_free(p);csr_free(&A);
    /* Two separate q-blocks are not independent. */
    double E[]={3,0,0,0, 0,2,0,0, 0,0,4,2, 0,0,2,4};
    size_t ptr2[]={0,1,2},q2[]={2,3};lis_sc_blocks C={2,ptr2,q2};
    csr_from_dense(4,E,&A);p=NULL;
    CHECK(lis_sc_build(&p,&A,&C,LIS_SC_FULL,1e-12)==LIS_SC_COUPLED_BLOCKS);
    CHECK(p==NULL);
    csr_free(&A);
    /* unsorted CSR and nonfinite data rejected before allocations */
    size_t rp[]={0,2,3},ci[]={1,0,1};double vv[]={1,2,3};
    lis_sc_csr badcsr={2,3,rp,ci,vv};lis_sc_blocks Z={0,NULL,NULL};
    CHECK(lis_sc_build(&p,&badcsr,&Z,LIS_SC_FULL,1e-12)==LIS_SC_BAD_CSR);
    ci[0]=0;ci[1]=1;vv[0]=NAN;
    CHECK(lis_sc_build(&p,&badcsr,&Z,LIS_SC_FULL,1e-12)==LIS_SC_NONFINITE);
}
static void test_no_internal(void){
    double D[]={4,1, 2,3};lis_sc_csr A;lis_sc_plan *p=NULL;
    lis_sc_blocks Z={0,NULL,NULL};
    csr_from_dense(2,D,&A);
    CHECK(lis_sc_build(&p,&A,&Z,LIS_SC_FULL,1e-13)==LIS_SC_OK);
    double x[]={1.0,3.0},b[2],red[2],xr[2];
    matvec(&A,x,b);
    CHECK(lis_sc_rhs(p,b,red)==LIS_SC_OK);
    CHECK(relative(red,b,2)==0);
    CHECK(lis_sc_reconstruct(p,x,b,xr)==LIS_SC_OK);
    CHECK(relative(xr,x,2)==0);
    /* Projected modes and RHS remain unchanged if invalid input is detected. */
    double full_modes[]={1.0,2.0,3.0,NAN},reduced_modes[]={-91,-91,-91,-91};
    CHECK(lis_sc_project_modes(p,2,full_modes,reduced_modes)==LIS_SC_NONFINITE);
    CHECK(reduced_modes[0]==-91 && reduced_modes[1]==-91 &&
          reduced_modes[2]==-91 && reduced_modes[3]==-91);
    CHECK(lis_sc_project_modes(p,SIZE_MAX,full_modes,reduced_modes)==LIS_SC_SIZE);
    full_modes[3]=4.0;
    CHECK(lis_sc_project_modes(p,2,full_modes,reduced_modes)==LIS_SC_OK);
    CHECK(reduced_modes[0]==1.0 && reduced_modes[3]==4.0);
    double bad_rhs[]={1.0,NAN},unchanged[]={-70,-70};
    CHECK(lis_sc_rhs(p,bad_rhs,unchanged)==LIS_SC_NONFINITE);
    CHECK(unchanged[0]==-70 && unchanged[1]==-70);
    lis_sc_free(p);csr_free(&A);
}

/* A stored zero may become a live coupling while the CSR pattern stays
 * unchanged. Numeric reuse must preserve the structural Schur fill, and a
 * failed numerical update must leave the prior complete plan untouched. */
static void test_numeric_pattern_reuse(void){
    enum { N=6 };
    size_t rp[N+1],ci[N*N],bp[]={0,1,3},qd[]={3,4,5};
    double v[N*N],x[N],rhs[N],g[N],xr[N],u[3],su[3];
    lis_sc_csr A={N,N*N,rp,ci,v};
    lis_sc_blocks B={2,bp,qd};
    lis_sc_plan *p=NULL,*reference=NULL;
    size_t k=0,i,j;
    for(i=0;i<N;i++){
        rp[i]=k;
        for(j=0;j<N;j++){
            ci[k]=j;
            v[k]=(i==j) ? 5.0+0.1*i : 0.0;
            k++;
        }
        x[i]=sin(0.23*(i+1));
    }
    rp[N]=k;
    /* Initial case: three independent physical DOFs. */
    CHECK(lis_sc_build(&p,&A,&B,LIS_SC_FULL,1e-13)==LIS_SC_OK);
    if(!p)return;
    double old_values[9]={0};
    const lis_sc_csr *initial=lis_sc_matrix(p);
    for(i=0;i<initial->nnz;i++){
        size_t row=0;
        while(row+1<initial->n && i>=initial->rowptr[row+1])row++;
        old_values[row*3+initial->colind[i]]=initial->values[i];
    }
    /* Activate previously zero, structurally existing one-way edges.
     * q3 belongs to block 0; q4,q5 belong to block 1. */
    v[0*N+3]=0.3;
    v[3*N+1]=0.12;
    v[2*N+4]=-0.23;
    v[4*N+0]=0.38;
    v[2*N+5]=-0.08;
    v[5*N+1]=0.05;
    v[4*N+5]=0.17;
    v[5*N+4]=0.11;
    CHECK(lis_sc_build(&reference,&A,&B,LIS_SC_FULL,1e-13)==LIS_SC_OK);
    CHECK(lis_sc_build(&p,&A,&B,LIS_SC_NUMERIC,1e-13)==LIS_SC_OK);
    if(reference && p){
        const lis_sc_csr *R=lis_sc_matrix(reference),*S=lis_sc_matrix(p);
        CHECK(S->n==R->n && S->nnz==R->nnz);
        CHECK(memcmp(S->rowptr,R->rowptr,(S->n+1)*sizeof(size_t))==0);
        CHECK(memcmp(S->colind,R->colind,S->nnz*sizeof(size_t))==0);
        for(k=0;k<S->nnz;k++)CHECK(fabs(S->values[k]-R->values[k])<1e-14);
        matvec(&A,x,rhs);
        CHECK(lis_sc_rhs(p,rhs,g)==LIS_SC_OK);
        const size_t *map=lis_sc_physical_to_full(p);
        for(i=0;i<3;i++)u[i]=x[map[i]];
        matvec(S,u,su);
        CHECK(relative(su,g,3)<1e-13);
        CHECK(lis_sc_reconstruct(p,u,rhs,xr)==LIS_SC_OK);
        CHECK(relative(xr,x,N)<1e-13);
        double rr=0;
        CHECK(lis_sc_true_residual(p,rhs,xr,&rr)==LIS_SC_OK && rr<1e-13);
        /* A second numerical update modifies local block and physical
         * coupling values while preserving the exact CSR structure. */
        v[0*N+3]*=0.5;
        v[4*N+5]*=1.5;
        CHECK(lis_sc_build(&p,&A,&B,LIS_SC_NUMERIC,1e-13)==LIS_SC_OK);
        lis_sc_free(reference);reference=NULL;
        CHECK(lis_sc_build(&reference,&A,&B,LIS_SC_FULL,1e-13)==LIS_SC_OK);
        if(reference){
            R=lis_sc_matrix(reference);S=lis_sc_matrix(p);
            CHECK(S->nnz==R->nnz);
            for(k=0;k<S->nnz;k++)CHECK(fabs(S->values[k]-R->values[k])<1e-14);
        }
        /* Coupling between distinct internal blocks becomes nonzero, even
         * though the pattern was always dense.  Refuse and roll back. */
        lis_sc_plan *kept=p;
        S=lis_sc_matrix(p);
        double *snapshot=(double*)malloc(S->nnz*sizeof(double));
        if(!snapshot){fprintf(stderr,"OOM\n");exit(2);}
        memcpy(snapshot,S->values,S->nnz*sizeof(double));
        /* A singular first block fails after acquiring the cached map.
         * The next update must still be able to use the original plan. */
        {
            double saved=v[3*N+3];
            v[3*N+3]=0.0;
            CHECK(lis_sc_build(&p,&A,&B,LIS_SC_NUMERIC,1e-13)==LIS_SC_SINGULAR_BLOCK);
            CHECK(p==kept);
            v[3*N+3]=saved;
        }
        v[3*N+4]=0.07;
        CHECK(lis_sc_build(&p,&A,&B,LIS_SC_NUMERIC,1e-13)==LIS_SC_COUPLED_BLOCKS);
        CHECK(p==kept);
        CHECK(memcmp(snapshot,lis_sc_matrix(p)->values,S->nnz*sizeof(double))==0);
        free(snapshot);
        v[3*N+4]=0.0;
        CHECK(lis_sc_build(&p,&A,&B,LIS_SC_REUSE_ALL,1e-13)==LIS_SC_OK);
        v[1*N+5]=0.01;
        CHECK(lis_sc_build(&p,&A,&B,LIS_SC_REUSE_ALL,1e-13)==LIS_SC_PATTERN_MISMATCH);
        CHECK(lis_sc_build(&p,&A,&B,LIS_SC_NUMERIC,1e-13)==LIS_SC_OK);
    }
    /* Original snapshot is not modified by any numeric rebuild. */
    for(i=0;i<3;i++)for(j=0;j<3;j++)if(i==j)
        CHECK(old_values[3*i+j]>0);
    lis_sc_free(reference);lis_sc_free(p);
}

static unsigned rndstate=0xC0FFEEu;
static unsigned rng(void){rndstate=rndstate*1664525u+1013904223u;return rndstate;}
/* The condensed pattern against its definition: entries between physical unknowns,
 * the diagonal, and all pairs of neighbors of a block. Values may be zero. */
static void test_condensed_pattern(void){
    unsigned int state=2024,trial;
#define RND() (state=state*1664525u+1013904223u,(state>>16)&0x7fff)
    for(trial=0;trial<400;trial++){
        enum { M=12 };
        /* Two blocks, interleaved with the physical unknowns. */
        static const size_t bp[3]={0,2,5},bd[5]={7,1,10,4,3};
        static const int block[M]={-1,0,-1,1,1,-1,-1,0,-1,-1,1,-1};
        lis_sc_blocks B={2,bp,bd};
        size_t rp[M+1]={0},ci[M*M],i,j,b,nz=0,wrong=0;
        double v[M*M];
        int has[M][M],near[2][M]={{0}};
        lis_sc_csr a={M,0,rp,ci,v};
        lis_sc_plan *p=NULL;
        for(i=0;i<M;i++){
            for(j=0;j<M;j++){
                has[i][j]=i==j?block[i]>=0||RND()%4!=0:RND()%100<10+trial%60;
                if(block[i]>=0&&block[j]>=0&&block[i]!=block[j])has[i][j]=0;
                if(!has[i][j])continue;
                ci[nz]=j;v[nz++]=i==j?20:RND()%5?1+(double)(RND()%9)/9:0;
                if(block[i]>=0&&block[j]<0)near[block[i]][j]=1;
                if(block[j]>=0&&block[i]<0)near[block[j]][i]=1;
            }
            rp[i+1]=nz;
        }
        a.nnz=nz;
        CHECK(lis_sc_build(&p,&a,&B,LIS_SC_FULL,1e-13)==LIS_SC_OK);
        if(p){
            const lis_sc_csr *S=lis_sc_matrix(p);
            const size_t *map=lis_sc_physical_to_full(p);
            for(i=0;i<S->n;i++){
                size_t k=S->rowptr[i];
                for(j=0;j<S->n;j++){
                    int want=i==j||has[map[i]][map[j]];
                    for(b=0;b<2;b++)want|=near[b][map[i]]&&near[b][map[j]];
                    if(want&&(k>=S->rowptr[i+1]||S->colind[k++]!=j))wrong++;
                }
                if(k!=S->rowptr[i+1])wrong++;
            }
            CHECK(wrong==0);
        }
        /* Record the map, then activate stored zeros. Stage two independent
         * candidates and compare with a fresh build after releasing the base. */
        CHECK(lis_sc_build(&p,&a,&B,LIS_SC_NUMERIC,1e-13)==LIS_SC_OK);
        for(i=0;i<nz;i++)v[i]=v[i]==0.0?-0.25:v[i]*0.75;
        {
            lis_sc_plan *next=NULL,*discard=NULL,*ref=NULL;
            CHECK(lis_sc_stage(&next,p,&a,&B,LIS_SC_NUMERIC,1e-13)==LIS_SC_OK);
            CHECK(lis_sc_stage(&discard,p,&a,&B,LIS_SC_NUMERIC,1e-13)==LIS_SC_OK);
            lis_sc_free(discard);
            lis_sc_free(p);
            p=next;
            CHECK(lis_sc_build(&ref,&a,&B,LIS_SC_FULL,1e-13)==LIS_SC_OK);
            if(p && ref){
                const lis_sc_csr *x=lis_sc_matrix(p),*y=lis_sc_matrix(ref);
                CHECK(x->nnz==y->nnz && !memcmp(x->values,y->values,x->nnz*sizeof(double)));
                CHECK(lis_sc_build(&p,&a,&B,LIS_SC_NUMERIC,1e-13)==LIS_SC_OK);
                x=lis_sc_matrix(p);
                CHECK(x->nnz==y->nnz && !memcmp(x->values,y->values,y->nnz*sizeof(double)));
            }
            lis_sc_free(ref);
        }
        lis_sc_free(p);
    }
#undef RND
}

/* One physical unknown shared by many blocks, so its row is long, and blocks of very
 * different size and number of neighbors. Checked with S = Kuu - Kuq*inverse(Kqq)*Kqu,
 * where every Kqq is a multiple of the identity, for three sets of values. */
static void test_long_rows(void){
    enum { SMALL=600, PHYS=301, N=PHYS+SMALL+40+2 };
    /* physical: 0 hub, 1..300. blocks: SMALL of one unknown (hub, 1+b%300), one of 40
     * unknowns (hub), one of 2 unknowns (all physical ones). */
    size_t *bp=calloc(SMALL+3,sizeof(*bp)),*bd=calloc(N,sizeof(*bd)),b,i,j,wrong=0,step;
    double *D=calloc((size_t)N*N,sizeof(*D)),*want=calloc((size_t)PHYS*PHYS,sizeof(*want));
    lis_sc_plan *p=NULL;
    if(!bp||!bd||!D||!want)exit(2);
    for(i=0;i<N-PHYS;i++)bd[i]=PHYS+i;
    for(b=0;b<=SMALL;b++)bp[b]=b;
    bp[SMALL+1]=SMALL+40;bp[SMALL+2]=SMALL+42;
    for(step=0;step<3;step++){
        lis_sc_csr a;
        lis_sc_blocks B={SMALL+2,bp,bd};
        double c=0.25*(step+1);
        memset(D,0,(size_t)N*N*sizeof(*D));
        for(i=0;i<N;i++)D[i*N+i]=i<PHYS?4096:8;
#define LINK(q,u) (D[(q)*N+(u)]=c,D[(u)*N+(q)]=2*c)
        for(b=0;b<SMALL;b++){LINK(PHYS+b,0);LINK(PHYS+b,1+b%300);}
        for(i=0;i<40;i++)LINK(PHYS+SMALL+i,0);
        for(i=0;i<2;i++)for(j=0;j<PHYS;j++)LINK(PHYS+SMALL+40+i,j);
#undef LINK
        for(i=0;i<PHYS;i++)for(j=0;j<PHYS;j++){
            /* internal unknowns linked to both i and j */
            double both=2;
            if(!i&&!j)both+=SMALL+40;
            else if(!i||!j||i==j)both+=SMALL/300;
            want[i*PHYS+j]=(i==j?4096:0)-both*2*c*c/8;
        }
        csr_from_dense(N,D,&a);
        CHECK(lis_sc_build(&p,&a,&B,step?LIS_SC_NUMERIC:LIS_SC_FULL,1e-13)==LIS_SC_OK);
        if(p){
            const lis_sc_csr *S=lis_sc_matrix(p);
            CHECK(S->n==PHYS && S->nnz==(size_t)PHYS*PHYS);
            for(i=0;i<S->n;i++)for(j=S->rowptr[i];j<S->rowptr[i+1];j++)
                if(S->values[j]!=want[i*PHYS+S->colind[j]])wrong++; /* exact in binary */
        }
        csr_free(&a);
    }
    CHECK(wrong==0);
    lis_sc_free(p);
    free(bp);free(bd);free(D);free(want);
}
static void randomized_properties(void){
    for(size_t seed=0;seed<100;seed++){
        size_t n=8+(rng()%19),nb=1+(rng()%3),nq=nb+(rng()%3);
        size_t ptr[4]={0},qd[12],used[32]={0},next=0;
        double D[32*32]={0},x[32],b[32],g[32],u[32],recovered[32],Sx[32];
        lis_sc_csr A;lis_sc_plan *P=NULL;
        for(size_t k=0;k<nq;k++){
            size_t q=(k*7+seed*5)%n;
            while(used[q])q=(q+1)%n;
            used[q]=1;qd[k]=q;
        }
        for(size_t k=0;k<nb;k++){
            size_t count=nq/nb+(k<nq%nb);
            ptr[k]=next;next+=count;
        }
        ptr[nb]=nq;
        for(size_t i=0;i<n;i++){
            x[i]=((double)(rng()%2001)-1000.0)/1001.0;
            D[i*n+i]=used[i] ? 2.4 : 4.1;
        }
        for(size_t i=0;i<n;i++)for(size_t j=0;j<n;j++)if(i!=j){
            int bi=-1,bj=-1;
            for(size_t k=0;k<nq;k++){
                if(qd[k]==i)for(size_t r=0;r<nb;r++)if(k>=ptr[r]&&k<ptr[r+1])bi=(int)r;
                if(qd[k]==j)for(size_t r=0;r<nb;r++)if(k>=ptr[r]&&k<ptr[r+1])bj=(int)r;
            }
            if(bi>=0&&bj>=0&&bi!=bj)continue;
            if((rng()%5)!=0)continue;
            D[i*n+j]=((double)(rng()%101)-50.0)/680.0;
        }
        if(seed%11==0){
            /* Negative local pivot while retaining nonsingularity. */
            size_t q=qd[0];D[q*n+q]=-3.0;
        }
        csr_from_dense(n,D,&A);
        lis_sc_blocks B={nb,ptr,qd};
        lis_sc_status st=lis_sc_build(&P,&A,&B,LIS_SC_FULL,1e-13);
        CHECK(st==LIS_SC_OK);
        if(st==LIS_SC_OK){
            const lis_sc_csr *S=lis_sc_matrix(P);
            matvec(&A,x,b);
            CHECK(lis_sc_rhs(P,b,g)==LIS_SC_OK);
            const size_t *map=lis_sc_physical_to_full(P);
            for(size_t i=0;i<S->n;i++)u[i]=x[map[i]];
            matvec(S,u,Sx);
            CHECK(relative(Sx,g,S->n)<4e-12);
            CHECK(lis_sc_reconstruct(P,u,b,recovered)==LIS_SC_OK);
            CHECK(relative(recovered,x,n)<4e-12);
            double rr=0;
            CHECK(lis_sc_true_residual(P,b,recovered,&rr)==LIS_SC_OK && rr<4e-12);
        }
        lis_sc_free(P);csr_free(&A);
    }
}

#ifdef _OPENMP
/* Every row group has three writers, with varying block sizes and one-way
 * edges. Compare FULL, map construction and repeated map reads bitwise. */
static void test_parallel_blocks(void){
    /* Large enough for LIS_SC_PARALLEL_GRAIN. */
    enum { GROUPS=64, WIDTH=12, U=GROUPS*WIDTH, BLOCKS=GROUPS*3, N=U+GROUPS*24 };
    int saved=omp_get_max_threads();
    size_t bp[BLOCKS+1],bd[N-U],b,i,j,q=0,step;
    double *D=calloc((size_t)N*N,sizeof(*D));
    lis_sc_blocks B={BLOCKS,bp,bd};
    lis_sc_plan *serial=NULL,*parallel=NULL;
    if(!D)exit(2);
    for(i=0;i<N;i++)D[i*N+i]=12.5;
    for(b=0;b<BLOCKS;b++){
        size_t first=WIDTH*(b%GROUPS),m=6+2*(b/GROUPS);
        bp[b]=q;
        for(i=0;i<m;i++){
            size_t row=U+q;
            bd[q++]=row;
            for(j=0;j<=m;j++){
                size_t u=first+j;
                D[row*N+u]=(double)(b+i+1)/201;
                if(j!=1)D[u*N+row]=-0.3/(1+i+j);
            }
        }
    }
    bp[BLOCKS]=q;
    for(step=0;step<4;step++){
        lis_sc_csr A;
        lis_sc_reuse_mode mode=step?LIS_SC_NUMERIC:LIS_SC_FULL;
        D[U*N]+=0.125;
        csr_from_dense(N,D,&A);
        omp_set_num_threads(1);
        CHECK(lis_sc_build(&serial,&A,&B,mode,1e-13)==LIS_SC_OK);
        omp_set_num_threads(step%2?4:2);
        CHECK(lis_sc_build(&parallel,&A,&B,mode,1e-13)==LIS_SC_OK);
        if(serial && parallel){
            const lis_sc_csr *x=lis_sc_matrix(serial),*y=lis_sc_matrix(parallel);
            CHECK(x->nnz==y->nnz && !memcmp(x->values,y->values,x->nnz*sizeof(double)));
            if(step==3){
                lis_sc_plan *old=parallel;
                size_t r=U+bp[GROUPS];
                /* Make a block in the second color singular. */
                ((double*)A.values)[A.rowptr[r+1]-1]=0;
                CHECK(lis_sc_build(&parallel,&A,&B,mode,1e-13)==LIS_SC_SINGULAR_BLOCK);
                CHECK(parallel==old && !memcmp(x->values,y->values,x->nnz*sizeof(double)));
            }
        }
        csr_free(&A);
    }
    omp_set_num_threads(saved);
    lis_sc_free(serial);lis_sc_free(parallel);free(D);
}
#endif

/* nx x ny quadrilaterals, nodal unknowns per node and internal ones per element, in a
 * scrambled order. kind[i]: 0 nodal, else 1 + element of an internal unknown. */
static void element_mesh(size_t nx,size_t ny,size_t nodal,size_t internal,lis_sc_csr *a,int *kind){
    size_t nn=(nx+1)*(ny+1)*nodal,n=nn+nx*ny*internal,ex,ey,i,j,step=7;
    size_t *place=calloc(n,sizeof(*place));
    double *D=calloc(n*n,sizeof(*D));
    if(!place||!D)exit(2);
    for(;;step++){   /* a step that visits every place */
        size_t x=n,y=step;
        while(y){size_t z=x%y;x=y;y=z;}
        if(x==1)break;
    }
    for(i=0;i<n;i++)place[i]=(i*step+3)%n;
    for(ey=0;ey<ny;ey++)for(ex=0;ex<nx;ex++){
        size_t e=ey*nx+ex,q=0,dof[64],c[4]={ey*(nx+1)+ex,ey*(nx+1)+ex+1,(ey+1)*(nx+1)+ex,(ey+1)*(nx+1)+ex+1};
        for(i=0;i<4;i++)for(j=0;j<nodal;j++)dof[q++]=place[c[i]*nodal+j];
        for(j=0;j<internal;j++){dof[q]=place[nn+e*internal+j];kind[dof[q++]]=(int)e+1;}
        for(i=0;i<q;i++)for(j=0;j<q;j++)D[dof[i]*n+dof[j]]+=i==j?(double)q+1:-0.5;
    }
    csr_from_dense(n,D,a);
    free(D);free(place);
}
static int has_entry(const lis_sc_csr *a,size_t i,size_t j){
    size_t k;
    for(k=a->rowptr[i];k<a->rowptr[i+1];k++)if(a->colind[k]==j)return 1;
    return 0;
}
/* The definition, checked directly: elimination works and adds no entry. For an
 * unsymmetric pattern lis_sc_build may store zeros, which do not count. */
static void check_no_fill(int symmetric,const lis_sc_csr *a,size_t nb,const size_t *bp,const size_t *bd){
    lis_sc_blocks B={nb,bp,bd};
    lis_sc_plan *p=NULL;
    const lis_sc_csr *S;
    const size_t *map;
    size_t i,k,fill=0;
    CHECK(lis_sc_build(&p,a,&B,LIS_SC_FULL,1e-13)==LIS_SC_OK);
    if(!p)return;
    S=lis_sc_matrix(p);map=lis_sc_physical_to_full(p);
    CHECK(S->n+bp[nb]==a->n);
    for(i=0;i<S->n;i++)for(k=S->rowptr[i];k<S->rowptr[i+1];k++)
        if((symmetric||S->values[k]!=0.0) && !has_entry(a,map[i],map[S->colind[k]]))fill++;
    CHECK(fill==0);
    lis_sc_free(p);
}
static void test_find_blocks(void){
    static const size_t cases[][4]={{4,3,2,3},{4,3,3,9},{3,3,1,1},{5,2,2,2},{3,2,6,9},{4,4,3,0}};
    size_t c,i,nb,bp[400],bd[400];
    int kind[400];
    for(c=0;c<sizeof(cases)/sizeof(*cases);c++){
        size_t nx=cases[c][0],ny=cases[c][1],nodal=cases[c][2],in=cases[c][3],corners=0,inner=0,wrong=0;
        lis_sc_csr a;
        memset(kind,0,sizeof(kind));
        element_mesh(nx,ny,nodal,in,&a,kind);
        nb=99;
        CHECK(lis_sc_find_blocks(&a,1,32,&nb,bp,bd)==LIS_SC_OK);
        /* Every element has its internal unknowns in one block. The four corner nodes
         * belong to one element; they have the pattern of its internal unknowns. */
        CHECK(nb==(in?nx*ny:4));
        for(i=0;i<bp[nb];i++)if(kind[bd[i]])inner++;else corners++;
        CHECK(inner==in*nx*ny && corners==4*nodal);
        for(i=0;i<nb;i++){
            size_t k;
            int e=0;
            for(k=bp[i];k<bp[i+1];k++){
                if(kind[bd[k]]){if(e&&e!=kind[bd[k]])wrong++;e=kind[bd[k]];}
                if(k>bp[i]&&bd[k]<=bd[k-1])wrong++;
            }
        }
        CHECK(wrong==0);
        check_no_fill(1,&a,nb,bp,bd);
        /* Limits: nothing is large enough, or everything is too large. */
        CHECK(lis_sc_find_blocks(&a,33,64,&nb,bp,bd)==LIS_SC_OK && nb==0 && bp[0]==0);
        if(!in){CHECK(lis_sc_find_blocks(&a,nodal+1,32,&nb,bp,bd)==LIS_SC_OK && nb==0);}
        csr_free(&a);
    }
}
static void test_find_blocks_special(void){
    /* Star: eliminating the centre 0 would couple the others; every ray qualifies. */
    double star[16]={4,1,1,1, 1,4,0,0, 1,0,4,0, 1,0,0,4};
    /* Unsymmetric: 0 refers to 1, 1 does not refer to 0, row 2 refers to both. */
    double oneway[9]={4,1,0, 0,4,1, 1,1,4};
    /* 0,1 isolated from 2,3,4: no unknown of that component would remain. */
    double split[25]={4,1,0,0,0, 1,4,0,0,0, 0,0,4,1,1, 0,0,1,4,1, 0,0,1,1,4};
    /* Row 2 has no diagonal entry: it is no block, and eliminating 0,1 would add one. */
    double saddle[9]={4,1,1, 1,4,1, 1,1,0};
    size_t nb=0,bp[6],bd[5];
    size_t rp[]={0,2,2},ci[]={1,0};
    double v[]={1,2};
    lis_sc_csr a,bad={2,2,rp,ci,v};
    csr_from_dense(4,star,&a);
    CHECK(lis_sc_find_blocks(&a,1,4,&nb,bp,bd)==LIS_SC_OK && nb==3 && bd[0]==1 && bd[1]==2 && bd[2]==3);
    check_no_fill(1,&a,nb,bp,bd);
    CHECK(lis_sc_find_blocks(&a,0,4,&nb,bp,bd)==LIS_SC_BAD_ARGUMENT);
    CHECK(lis_sc_find_blocks(&a,3,2,&nb,bp,bd)==LIS_SC_BAD_ARGUMENT);
    CHECK(lis_sc_find_blocks(&a,1,4,NULL,bp,bd)==LIS_SC_BAD_ARGUMENT);
    CHECK(lis_sc_find_blocks(NULL,1,4,&nb,bp,bd)==LIS_SC_BAD_ARGUMENT);
    nb=7;
    CHECK(lis_sc_find_blocks(&bad,1,4,&nb,bp,bd)==LIS_SC_BAD_CSR && nb==7);
    csr_free(&a);
    csr_from_dense(3,oneway,&a);
    CHECK(lis_sc_find_blocks(&a,1,3,&nb,bp,bd)==LIS_SC_OK);
    check_no_fill(0,&a,nb,bp,bd);
    csr_free(&a);
    csr_from_dense(5,split,&a);
    CHECK(lis_sc_find_blocks(&a,1,5,&nb,bp,bd)==LIS_SC_OK && nb==0);
    csr_free(&a);
    csr_from_dense(3,saddle,&a);
    CHECK(lis_sc_find_blocks(&a,1,3,&nb,bp,bd)==LIS_SC_OK && nb==0);
    csr_free(&a);
}
/* Nodes of a single element join its internal unknowns; max_size keeps them apart. */
static void test_find_blocks_limits(void){
    size_t nb,bp[400],bd[400],i,nodal=0;
    int kind[400]={0};
    lis_sc_csr a;
    /* 0..2 internal, 3 and 4 kept; the entry 0,1 is stored as zero. */
    double D[25]={9,0,1,1,1, 0,9,1,1,1, 1,1,9,1,1, 1,1,1,9,0, 1,1,1,0,9};
    size_t rp[6],ci[25];
    lis_sc_blocks B;
    lis_sc_plan *p=NULL;
    element_mesh(4,3,3,9,&a,kind);
    CHECK(lis_sc_find_blocks(&a,4,32,&nb,bp,bd)==LIS_SC_OK && nb==12 && bp[nb]==120);
    for(i=0;i<bp[nb];i++)nodal+=!kind[bd[i]];
    CHECK(nodal==12);
    check_no_fill(1,&a,nb,bp,bd);
    CHECK(lis_sc_find_blocks(&a,4,9,&nb,bp,bd)==LIS_SC_OK && nb==8 && bp[nb]==72);
    for(nodal=0,i=0;i<bp[nb];i++)nodal+=!kind[bd[i]];
    CHECK(nodal==0);
    check_no_fill(1,&a,nb,bp,bd);
    csr_free(&a);
    /* Stored zeros count as entries, omitted ones do not. */
    for(i=0;i<25;i++)ci[i]=i%5;
    for(i=0;i<6;i++)rp[i]=5*i;
    a=(lis_sc_csr){5,25,rp,ci,D};
    CHECK(lis_sc_find_blocks(&a,1,5,&nb,bp,bd)==LIS_SC_OK && nb==0); /* all equal: isolated */
    csr_from_dense(5,D,&a);
    CHECK(lis_sc_find_blocks(&a,1,5,&nb,bp,bd)==LIS_SC_OK);
    check_no_fill(1,&a,nb,bp,bd);
    csr_free(&a);
    /* A singular block is found and refused by the elimination. */
    {
        double E[16]={1,1,1,0, 1,1,1,0, 1,1,9,1, 0,0,1,9};
        csr_from_dense(4,E,&a);
        CHECK(lis_sc_find_blocks(&a,2,2,&nb,bp,bd)==LIS_SC_OK && nb==1 && bd[0]==0 && bd[1]==1);
        B=(lis_sc_blocks){nb,bp,bd};
        CHECK(lis_sc_build(&p,&a,&B,LIS_SC_FULL,1e-13)==LIS_SC_SINGULAR_BLOCK && !p);
        csr_free(&a);
    }
}
/* Random patterns against the definition; for symmetric ones the result is complete. */
static void test_find_blocks_random(void){
    unsigned int state=12345,trial;
    size_t found=0;
    for(trial=0;trial<600;trial++){
        size_t n=4+trial%9,i,j,k,nb,bp[14],bd[13],expected=0;
        int sym=trial%3!=0,taken[13]={0};
        double D[169]={0};
        lis_sc_csr a;
#define RND() (state=state*1664525u+1013904223u,(state>>16)&0x7fff)
        for(i=0;i<n;i++)D[i*n+i]=30;
        for(i=0;i<n;i++)for(j=0;j<n;j++)if(i!=j&&(!sym||i<j)&&RND()%100<20+trial%50){
            D[i*n+j]=1+(double)(RND()%7)/7;
            if(sym)D[j*n+i]=D[i*n+j];
        }
#undef RND
        csr_from_dense(n,D,&a);
        CHECK(lis_sc_find_blocks(&a,1,3,&nb,bp,bd)==LIS_SC_OK);
        found+=nb;
        check_no_fill(sym,&a,nb,bp,bd);
        if(sym){
            for(i=0;i<n;i++)if(!taken[i]){
                size_t members=0,degree=0;
                int clique=1;
                for(j=0;j<n;j++){
                    for(k=0;k<n&&(D[i*n+k]!=0)==(D[j*n+k]!=0);k++);
                    if(k==n){members++;taken[j]=1;}
                }
                for(j=0;j<n;j++)if(D[i*n+j]!=0){
                    degree++;
                    for(k=0;k<n;k++)if(D[i*n+k]!=0&&D[j*n+k]==0)clique=0;
                }
                if(clique&&members<=3&&degree>members)expected++;
            }
            CHECK(nb==expected);
        }
        csr_free(&a);
    }
    CHECK(found>200);
}

int main(void){
#ifdef _OPENMP
    test_parallel_blocks();
#endif
    test_find_blocks();test_find_blocks_special();test_find_blocks_limits();test_find_blocks_random();
    randomized_properties();
    test_condensed_pattern();
    test_long_rows();
    test_numeric_pattern_reuse();
    exercise_mixed(0,0);exercise_mixed(1,0);exercise_mixed(1,1);
    test_one_way();test_atomic_errors();test_no_internal();
    printf("condensation core: %d assertions, %d failures\n",tests,errors);
    return errors?1:0;
}
