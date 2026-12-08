/* Explicit block rows, inspired by field split and Schur strategies.
 * No general-purpose field inference or production mixed FE spaces. */
static double coupling(int i){return 0.3+0.02*(i%5);}
static int thermo_row(int i,LIS_INT *j,LIS_SCALAR *v,void *arg){
    int n=*(int *)arg,field=i/n,r=i%n,k=0;
    if(r){j[k]=i-1;v[k++]=-1;}
    j[k]=i;v[k++]=field?4:3;
    if(r+1<n){j[k]=i+1;v[k++]=-1;}
    if(!field){j[k]=n+i;v[k++]=-coupling(r);}
    return k;
}
static LIS_INT thermo(const struct config *c){
    int n=c->n,i,step,split=!strcmp(c->variant,"split");LIS_INT rc;
    LIS_MATRIX K=NULL,T=NULL,A=NULL;struct linear k={0},t={0},a={0};struct report rep;
    double *mem=NULL,*truth,*b,*x,*rhs,*f,st,e0,e1;
    mem=calloc((size_t)9*n,sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    truth=mem;b=truth+2*n;x=b+2*n;rhs=x+2*n;f=rhs+n;
    TRY(chain(n,0,3,-1,-1,0,&K));TRY(chain(n,0,4,-1,-1,0,&T));
    TRY(make(2*n,7*n,thermo_row,&n,&A));
    if(split){TRY(lin_open(&k,K,"-i cg -p jacobi",c->maxiter,0,0));TRY(lin_open(&t,T,"-i cg -p jacobi",c->maxiter,0,0));}
    else TRY(lin_open(&a,A,"-i fgmres -p jacobi",c->maxiter,0,0));
    header();
    for(step=0;step<4;step++){
        memset(&rep,0,sizeof(rep));st=lis_wtime();
        for(i=0;i<n;i++){truth[i]=0.1+sin(0.13*i+0.02*step);truth[n+i]=0.2+cos(0.17*i+0.03*step);}
        for(i=0;i<n;i++){
            b[i]=chain_action(truth,i,n,3,-1,-1,0)-coupling(i)*truth[n+i];
            b[n+i]=chain_action(truth+n,i,n,4,-1,-1,0);
        }
        if(split){
            TRY(lin_solve(&t,b+n,x+n,0,&rep));
            for(i=0;i<n;i++)rhs[i]=b[i]+coupling(i)*x[n+i];
            TRY(lin_solve(&k,rhs,x,0,&rep));
        }else TRY(lin_solve(&a,b,x,0,&rep));
        for(i=0;i<n;i++){
            f[i]=chain_action(x,i,n,3,-1,-1,0)-coupling(i)*x[n+i]-b[i];
            f[n+i]=chain_action(x+n,i,n,4,-1,-1,0)-b[n+i];
        }
        e0=norm(f,n)/fmax(1,norm(b,n));e1=norm(f+n,n)/fmax(1,norm(b+n,n));
        TRY(emit(c,step,2*n,A->nnz,&rep,error(x,truth,2*n),residual(A,b,x),e0,e1,0,0,0,0,lis_wtime()-st));
    }
done:
    lin_close(&a);lin_close(&t);lin_close(&k);
    if(A)lis_matrix_destroy(A);
    if(T)lis_matrix_destroy(T);
    if(K)lis_matrix_destroy(K);
    free(mem);return rc;
}
struct constraint_row{int len,j[4];double v[4];};
struct saddle_ctx{LIS_MATRIX K;int m;const struct constraint_row *g;double c;};
static double gvalue(const struct constraint_row *g,int i){
    int k;for(k=0;k<g->len;k++)if(g->j[k]==i)return g->v[k];return 0;
}
static double gdot(const struct constraint_row *g,const double *u){
    double z=0;int j;for(j=0;j<g->len;j++)z+=g->v[j]*u[g->j[j]];return z;
}
static int saddle_row(int i,LIS_INT *j,LIS_SCALAR *v,void *arg){
    struct saddle_ctx *s=arg;int n=s->K->n,k=0,p;double x;
    if(i<n){
        for(p=s->K->ptr[i];p<s->K->ptr[i+1];p++){j[k]=s->K->index[p];v[k++]=s->K->value[p];}
        for(p=0;p<s->m;p++)if((x=gvalue(&s->g[p],i))!=0){j[k]=n+p;v[k++]=x;}
    }else{
        const struct constraint_row *g=&s->g[i-n];
        for(p=0;p<g->len;p++){j[k]=g->j[p];v[k++]=g->v[p];}
        j[k]=i;v[k++]=-s->c;
    }
    return k;
}
static LIS_INT saddle(LIS_MATRIX K,int m,const struct constraint_row *g,double c,LIS_MATRIX *A){
    struct saddle_ctx ctx={K,m,g,c};return make(K->n+m,K->nnz+9*m,saddle_row,&ctx,A);
}
static void saddle_action(LIS_MATRIX K,int m,const struct constraint_row *g,double c,const double *x,double *b){
    int n=K->n,i,j;action(K,x,b);
    for(i=0;i<m;i++){
        for(j=0;j<g[i].len;j++)b[g[i].j[j]]+=g[i].v[j]*x[n+i];
        b[n+i]=gdot(&g[i],x)-c*x[n+i];
    }
}
static void saddle_options(const struct config *c,int n,char *out,size_t cap){
    snprintf(out,cap,"-i fgmres -p kkt -kkt_primal %d -kkt_triangular %d",n,!strcmp(c->variant,"dense")?2:1);
}
/* Q1 displacement stiffness with independent, disjoint patch divergence
 * constraints. This is a controlled mixed algebraic fixture, not a
 * claim of an inf-sup-stable general displacement-pressure FE pair. */
static LIS_INT mixed(const struct config *c){
    int side=c->side,nodes=side*side,n=2*nodes,m=0,i,j,k,a,bidx,step,total;
    LIS_MATRIX K=NULL,A=NULL;LIS_INT rc;struct constraint_row g[64];struct linear l={0};struct report rep;
    double *mem=NULL,*truth,*b,*x,*f,st,e0,e1,stabilization=c->p->model==INCOMP?0:0.2;
    char options[120];
    TRY(fea_q1_build(2,side,nodes,&K));
    for(j=0;j+1<side;j+=2)for(i=1;i+1<side;i+=2){
        a=i+j*side;bidx=a+1;
        g[m].len=4;g[m].j[0]=a;g[m].j[1]=bidx;g[m].j[2]=nodes+a;g[m].j[3]=nodes+a+side;
        g[m].v[0]=g[m].v[2]=-1;g[m].v[1]=g[m].v[3]=1;m++;
    }
    if(!m||m>64){rc=LIS_ERR_ILL_ARG;goto done;}
    total=n+m;mem=calloc((size_t)4*total,sizeof(*mem));if(!mem){rc=LIS_OUT_OF_MEMORY;goto done;}
    truth=mem;b=truth+total;x=b+total;f=x+total;
    TRY(saddle(K,m,g,stabilization,&A));saddle_options(c,n,options,sizeof(options));
    TRY(lin_open(&l,A,options,c->maxiter,0,0));header();
    for(step=0;step<4;step++){
        memset(&rep,0,sizeof(rep));st=lis_wtime();
        for(i=0;i<n;i++)truth[i]=(i%nodes)%side==0?0:0.1*sin(0.11*i+0.04*step);
        for(i=0;i<m;i++){
            truth[n+i]=0.15*cos(0.19*i+0.03*step);
            if(!stabilization){
                truth[g[i].j[1]]=truth[g[i].j[0]];
                truth[g[i].j[3]]=truth[g[i].j[2]];
            }
        }
        saddle_action(K,m,g,stabilization,truth,b);
        if(!stabilization)for(i=0;i<m;i++)b[n+i]=0;
        TRY(lin_solve(&l,b,x,0,&rep));
        saddle_action(K,m,g,stabilization,x,f);
        for(k=0;k<total;k++)f[k]-=b[k];
        e0=norm(f,n)/fmax(1,norm(b,n));e1=norm(f+n,m)/fmax(1,norm(b+n,m));
        TRY(emit(c,step,total,A->nnz,&rep,error(x,truth,total),residual(A,b,x),e0,e1,stabilization,stabilization,m,0,lis_wtime()-st));
    }
done:
    lin_close(&l);
    if(A)lis_matrix_destroy(A);
    if(K)lis_matrix_destroy(K);
    free(mem);return rc;
}
/* Primal-dual active set for four unilateral upper displacement bounds.
 * Active equations are explicitly rebuilt as the set changes. No reuse
 * across changed dimensions and no artificial multiplier regularization. */
static LIS_INT contact(const struct config *c){
    int n=c->n,i,j,k,m,step,outer,mask=0,next,target,ids[4],map[4],nnz=0;
    LIS_MATRIX K=NULL,A=NULL;LIS_INT rc;struct constraint_row g[4];struct report rep;
    double *mem=NULL,*truth,*load,*b,*x,*f,lambda[4],true_lambda[4],st,e,eq,comp,violation;
    char options[120];
    mem=calloc((size_t)5*(n+4),sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    truth=mem;load=truth+n+4;b=load+n+4;x=b+n+4;f=x+n+4;
    TRY(chain(n,0,3,-1,-1,0,&K));header();
    for(j=0;j<4;j++)ids[j]=(j+1)*n/5;
    for(step=0;step<4;step++){
        memset(&rep,0,sizeof(rep));st=lis_wtime();target=step%2?10:5;
        for(i=0;i<n;i++)truth[i]=0.04*sin(0.13*i+0.03*step);
        for(j=0;j<4;j++){
            truth[ids[j]]=target&(1<<j)?0.2:0.05;
            true_lambda[j]=target&(1<<j)?0.3+0.03*j:0;
        }
        for(i=0;i<n;i++)load[i]=chain_action(truth,i,n,3,-1,-1,0);
        for(j=0;j<4;j++)load[ids[j]]+=true_lambda[j];
        for(outer=0;outer<20;outer++){
            m=0;memset(lambda,0,sizeof(lambda));
            for(j=0;j<4;j++)if(mask&(1<<j)){
                g[m].len=1;g[m].j[0]=ids[j];g[m].v[0]=1;map[m]=j;m++;
            }
            memcpy(b,load,(size_t)n*sizeof(*b));
            if(m){
                for(k=0;k<m;k++)b[n+k]=0.2;
                TRY(saddle(K,m,g,0,&A));saddle_options(c,n,options,sizeof(options));
                TRY(once(A,b,x,options,c->maxiter,&rep));nnz=A->nnz;
                for(k=0;k<m;k++)lambda[map[k]]=x[n+k];
                lis_matrix_destroy(A);A=NULL;
            }else{
                TRY(once(K,b,x,"-i cg -p jacobi",c->maxiter,&rep));nnz=K->nnz;
            }
            next=mask;
            for(j=0;j<4;j++){
                if(mask&(1<<j)){if(lambda[j]<-1e-9)next&=~(1<<j);}
                else if(x[ids[j]]>0.2+1e-9)next|=1<<j;
            }
            if(next==mask)break;
            mask=next;
        }
        if(outer==20||mask!=target){rc=LIS_MAXITER;goto done;}
        for(i=0;i<n;i++)f[i]=chain_action(x,i,n,3,-1,-1,0)-load[i];
        comp=violation=0;
        for(j=0;j<4;j++){
            f[ids[j]]+=lambda[j];
            comp=fmax(comp,fabs(lambda[j]*(0.2-x[ids[j]])));
            violation=fmax(violation,fmax(0,fmax(-lambda[j],x[ids[j]]-0.2)));
        }
        eq=norm(f,n)/fmax(1,norm(load,n));
        e=fmax(error(x,truth,n),error(lambda,true_lambda,4));
        TRY(emit(c,step,n+m,nnz,&rep,e,eq,violation,comp,mask,target,m,outer+1,lis_wtime()-st));
    }
done:
    if(A)lis_matrix_destroy(A);
    if(K)lis_matrix_destroy(K);
    free(mem);return rc;
}
