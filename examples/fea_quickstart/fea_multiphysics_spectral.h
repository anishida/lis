/* Fixed-pattern complex-as-real, shifted pencils and adjoints.
 * The application owns the spectral selection and physical certificates. */
struct harmonic_ctx{int n,term;double damping;};
static int harmonic_row(int i,LIS_INT *j,LIS_SCALAR *v,void *arg){
    struct harmonic_ctx *c=arg;int n=c->n,r=i%n,k=0;
    if(c->term==2){j[0]=(i+n)%(2*n);v[0]=i<n?-c->damping:c->damping;return 1;}
    if(c->term==0&&r){j[k]=i-1;v[k++]=-1;}
    j[k]=i;v[k++]=c->term==0?3:1;
    if(c->term==0&&r+1<n){j[k]=i+1;v[k++]=-1;}
    return k;
}
static LIS_INT harmonic(const struct config *c){
    int n=c->n,i,k,step,near=!strcmp(c->variant,"near-resonance"),fresh=near||!strcmp(c->variant,"ilutp");
    char options[64];
    struct harmonic_ctx ctx={n,0,near?1e-4:0.25};struct linear l={0};struct report rep;
    LIS_MATRIX terms[3]={NULL,NULL,NULL},A=NULL;LIS_CSR_AFFINE plan=NULL;LIS_INT rc;
    LIS_SCALAR coeff[3];double freq[]={0.5,1.1,1.4,1.65},w;
    double *mem=NULL,*truth,*b,*x,*f,st,e0,e1;
    mem=calloc((size_t)8*n,sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    truth=mem;b=truth+2*n;x=b+2*n;f=x+2*n;
    if(near){
        double theta=acos(-1.0)*(n/3)/(n+1),lambda=3-2*cos(theta);
        freq[0]=sqrt(lambda-1e-3);freq[1]=sqrt(lambda-1e-5);freq[2]=sqrt(lambda);freq[3]=sqrt(lambda+1e-3);
    }
    for(k=0;k<3;k++){ctx.term=k;TRY(make(2*n,6*n,harmonic_row,&ctx,&terms[k]));}
    header();
    for(step=0;step<4;step++){
        memset(&rep,0,sizeof(rep));st=lis_wtime();w=freq[step];
        coeff[0]=1;coeff[1]=-w*w;coeff[2]=w;
        if(!step){
            TRY(lis_csr_affine_create(3,terms,coeff,8*n,&plan,&A));
            if(near){
                TRY(lin_open(&l,A,"-i fgmres -p ilut -ilutp 1 -ilut_drop 0.005 -ilut_rate 2 -ilutp_threshold 0.5",c->maxiter,0,1));
            }else if(fresh){
                TRY(lin_open(&l,A,"-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0",c->maxiter,0,1));
            }else{
                TRY(lin_open(&l,A,"-i fgmres -p jacobi",c->maxiter,1,0));
                /* Short restarted Jacobi FGMRES may stagnate near resonance.
                 * The bounded small reference uses a full-dimension restart,
                 * not a weakened residual tolerance. */
                snprintf(options,sizeof(options),"-restart %d",2*n);
                TRY(lis_solver_set_option(options,l.s));
            }
        }else TRY(lis_csr_affine_update(plan,coeff));
        for(i=0;i<n;i++){truth[i]=sin(0.13*i+0.02*step);truth[n+i]=0.3*cos(0.17*i+0.03*step);if(near)truth[i]+=sin(acos(-1.0)*(n/3)*(i+1)/(n+1));}
        for(i=0;i<n;i++){
            b[i]=chain_action(truth,i,n,3-w*w,-1,-1,0)-ctx.damping*w*truth[n+i];
            b[n+i]=chain_action(truth+n,i,n,3-w*w,-1,-1,0)+ctx.damping*w*truth[i];
        }
        TRY(lin_solve(&l,b,x,fresh,&rep));
        for(i=0;i<n;i++){
            f[i]=chain_action(x,i,n,3-w*w,-1,-1,0)-ctx.damping*w*x[n+i]-b[i];
            f[n+i]=chain_action(x+n,i,n,3-w*w,-1,-1,0)+ctx.damping*w*x[i]-b[n+i];
        }
        e0=norm(f,n)/fmax(1,norm(b,n));e1=norm(f+n,n)/fmax(1,norm(b+n,n));
        TRY(emit(c,step,2*n,A->nnz,&rep,error(x,truth,2*n),norm(f,2*n)/fmax(1,norm(b,2*n)),e0,e1,w,w,0,0,lis_wtime()-st));
    }
done:
    lin_close(&l);lis_csr_affine_destroy(plan);
    for(k=0;k<3;k++)if(terms[k])lis_matrix_destroy(terms[k]);
    free(mem);return rc;
}
static const char *shift_options="-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0";
static double eigenvalue(int n,int j){return 3-2*cos(acos(-1.0)*j/(n+1));}
static double mass_norm(double *x,int n){
    int i;double z=0;for(i=0;i<n;i++)z=hypot(z,scale(i)*x[i]);return z;
}
/* Single eigenpair of a known SPD generalized pencil, nearest a
 * prescribed interior shift. Not a complete-spectrum extraction. */
static LIS_INT modal(const struct config *c){
    int n=c->n,i,k,iter,target=n/3,fresh=!strcmp(c->variant,"fresh");
    LIS_MATRIX terms[2]={NULL,NULL},A=NULL;LIS_CSR_AFFINE plan=NULL;LIS_INT rc;
    struct linear l={0};struct report rep={0};LIS_SCALAR coeff[2];
    double *mem=NULL,*u,*v,*b,*ku,*mu,*f,lambda=0,exact=eigenvalue(n,target),sigma,
        d,eq=HUGE_VAL,e,st=lis_wtime();
    mem=calloc((size_t)6*n,sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    u=mem;v=u+n;b=v+n;ku=b+n;mu=ku+n;f=mu+n;
    sigma=exact+0.2*(eigenvalue(n,target+1)-exact);
    coeff[0]=1;coeff[1]=-sigma;
    TRY(chain(n,1,3,-1,-1,0,&terms[0]));TRY(chain(n,1,1,0,0,0,&terms[1]));
    TRY(lis_csr_affine_create(2,terms,coeff,3*n,&plan,&A));
    TRY(lin_open(&l,A,shift_options,c->maxiter,0,1));
    for(i=0;i<n;i++)u[i]=sin(0.73*(i+1))+0.2*cos(0.19*(i+1));
    d=mass_norm(u,n);for(i=0;i<n;i++)u[i]/=d;
    for(iter=0;iter<60;iter++){
        for(i=0;i<n;i++)b[i]=scale(i)*scale(i)*u[i];
        TRY(lin_solve(&l,b,v,fresh,&rep));
        d=mass_norm(v,n);if(!isfinite(d)||d<=0){rc=LIS_BREAKDOWN;goto done;}
        for(i=0;i<n;i++)u[i]=v[i]/d;
        for(i=0;i<n;i++){ku[i]=chain_action(u,i,n,3,-1,-1,1);mu[i]=scale(i)*scale(i)*u[i];}
        lambda=dot(u,ku,n)/dot(u,mu,n);
        for(i=0;i<n;i++)f[i]=ku[i]-lambda*mu[i];
        eq=norm(f,n)/(norm(ku,n)+fabs(lambda)*norm(mu,n));
        if(isfinite(eq)&&eq<=1e-10)break;
    }
    if(iter==60){rc=LIS_MAXITER;goto done;}
    e=fabs(lambda-exact)/fmax(1,fabs(exact));
    /* Verify also proximity to the intended eigenvector up to sign. */
    for(i=0;i<n;i++)v[i]=sqrt(2.0/(n+1))*sin(acos(-1.0)*target*(i+1)/(n+1))/scale(i);
    for(i=0;i<n;i++)b[i]=scale(i)*scale(i)*v[i];
    d=dot(u,b,n)>=0?1:-1;for(i=0;i<n;i++)f[i]=u[i]-d*v[i];
    e=fmax(e,mass_norm(f,n));
    header();
    TRY(emit(c,0,n,A->nnz,&rep,e,eq,eq,fabs(mass_norm(u,n)-1),lambda,exact,0,iter+1,lis_wtime()-st));
done:
    lin_close(&l);lis_csr_affine_destroy(plan);
    for(k=0;k<2;k++)if(terms[k])lis_matrix_destroy(terms[k]);
    free(mem);return rc;
}
/* Inner solves on both sides of the first known critical load.
 * G is positive geometric stiffness in this sign convention.
 * This is not an outer buckling eigensolver or a stability certificate. */
static LIS_INT buckling(const struct config *c){
    int n=c->n,i,k,step;LIS_INT rc;LIS_MATRIX terms[2]={NULL,NULL},A=NULL;
    LIS_CSR_AFFINE plan=NULL;struct linear l={0};struct report rep;LIS_SCALAR coeff[2];
    double *mem=NULL,*truth,*b,*x,*f,st,critical=eigenvalue(n,1),gap=eigenvalue(n,2)-critical,
        shift,offset[]={-0.8,-0.2,0.2,0.8},eq;
    mem=calloc((size_t)4*n,sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    truth=mem;b=truth+n;x=b+n;f=x+n;
    TRY(chain(n,1,3,-1,-1,0,&terms[0]));TRY(chain(n,1,1,0,0,0,&terms[1]));header();
    for(step=0;step<4;step++){
        memset(&rep,0,sizeof(rep));st=lis_wtime();shift=critical+offset[step]*gap;
        coeff[0]=1;coeff[1]=-shift;
        if(!step){
            TRY(lis_csr_affine_create(2,terms,coeff,3*n,&plan,&A));
            TRY(lin_open(&l,A,shift_options,c->maxiter,0,1));
        }else TRY(lis_csr_affine_update(plan,coeff));
        for(i=0;i<n;i++)truth[i]=sin(0.13*i+0.02*step)+0.1*cos(0.03*i);
        for(i=0;i<n;i++)b[i]=chain_action(truth,i,n,3-shift,-1,-1,1);
        TRY(lin_solve(&l,b,x,1,&rep));
        for(i=0;i<n;i++)f[i]=chain_action(x,i,n,3-shift,-1,-1,1)-b[i];
        eq=norm(f,n)/fmax(1,norm(b,n));
        TRY(emit(c,step,n,A->nnz,&rep,error(x,truth,n),eq,eq,0,shift,critical,0,0,lis_wtime()-st));
    }
done:
    lin_close(&l);lis_csr_affine_destroy(plan);
    for(k=0;k<2;k++)if(terms[k])lis_matrix_destroy(terms[k]);
    free(mem);return rc;
}
static double load_derivative(int i){return 0.02*cos(0.11*i);}
static double objective_rhs(int i,double p){return 1+0.1*sin(0.17*i)+p*load_derivative(i);}
static LIS_INT objective(const struct config *c,double p,const double *q,double *out,struct report *rep){
    int n=c->n,i;LIS_INT rc;LIS_MATRIX A=NULL;double *mem=NULL,*b,*x;
    mem=calloc((size_t)2*n,sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    b=mem;x=b+n;
    TRY(chain(n,0,3,-1.2,-0.7,p,&A));
    for(i=0;i<n;i++)b[i]=objective_rhs(i,p);
    TRY(once(A,b,x,"-i fgmres -p jacobi",c->maxiter,rep));
    *out=dot(q,x,n);
done:
    if(A)lis_matrix_destroy(A);
    free(mem);return rc;
}
/* Actual primal/transpose solves and centered finite-difference
 * validation of dJ/dp; A is deliberately nonsymmetric. */
static LIS_INT adjoint(const struct config *c){
    int n=c->n,i;LIS_INT rc;LIS_MATRIX A=NULL,AT=NULL;struct report rep={0};
    double *mem=NULL,*b,*u,*q,*z,*f,p=0.4,h=1e-4,jp,jm,jp2,jm2,fd,fd2,gradient=0,dual,pr,ad,e,st=lis_wtime();
    mem=calloc((size_t)5*n,sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    b=mem;u=b+n;q=u+n;z=q+n;f=z+n;
    TRY(chain(n,0,3,-1.2,-0.7,p,&A));TRY(chain(n,0,3,-0.7,-1.2,p,&AT));
    for(i=0;i<n;i++){b[i]=objective_rhs(i,p);q[i]=0.5+0.2*cos(0.13*i);}
    TRY(once(A,b,u,"-i fgmres -p jacobi",c->maxiter,&rep));
    TRY(once(AT,q,z,"-i fgmres -p jacobi",c->maxiter,&rep));
    for(i=0;i<n;i++){
        f[i]=chain_action(u,i,n,3+p*deriv(i),-1.2,-0.7,0)-b[i];
        gradient+=z[i]*(load_derivative(i)-deriv(i)*u[i]);
    }
    pr=norm(f,n)/fmax(1,norm(b,n));
    for(i=0;i<n;i++)f[i]=chain_action(z,i,n,3+p*deriv(i),-0.7,-1.2,0)-q[i];
    ad=norm(f,n)/fmax(1,norm(q,n));
    dual=fabs(dot(q,u,n)-dot(z,b,n))/fmax(1,fabs(dot(q,u,n)));
    TRY(objective(c,p+h,q,&jp,&rep));TRY(objective(c,p-h,q,&jm,&rep));
    TRY(objective(c,p+0.5*h,q,&jp2,&rep));TRY(objective(c,p-0.5*h,q,&jm2,&rep));
    fd=(jp-jm)/(2*h);fd2=(jp2-jm2)/h;
    e=fmax(fabs(gradient-fd2),fabs(fd-fd2))/fmax(1,fabs(gradient));
    header();
    TRY(emit(c,0,n,A->nnz,&rep,e,dual,pr,ad,gradient,fd2,0,0,lis_wtime()-st));
done:
    if(AT)lis_matrix_destroy(AT);
    if(A)lis_matrix_destroy(A);
    free(mem);return rc;
}
