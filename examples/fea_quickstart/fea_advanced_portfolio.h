/* Multiple right hand sides: one shared block recurrence, or independent
 * scalar PCG baseline. Report shared iterations once per RHS row, not
 * as a sum. The scalar_steps column identifies native scalar rescue. */
static LIS_INT block_demo(const struct profile *p,LIS_INT n,enum policy policy,int maxiter)
{
    LIS_MATRIX A=NULL;LIS_VECTOR b[4]={NULL},x[4]={NULL},d=NULL;
    struct session s={0};struct report rep;struct profile scalar=*p;
    LIS_INT i,j,rc,steps=0,extra[4]={0};LIS_REAL rel[4];
    double *mem=NULL,*truth,*err,st,wall=0,e;
    mem=calloc((size_t)5*n,sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    truth=mem;err=mem+4*n;
    TRY(matrix(n,0,NULL,0,&A));TRY(lis_vector_duplicate(A,&d));
    for(i=0;i<n;i++)d->value[i]=1.0/3;
    for(j=0;j<4;j++){
        TRY(lis_vector_duplicate(A,&b[j]));TRY(lis_vector_duplicate(A,&x[j]));
        TRY(lis_vector_set_all(0,x[j]));
        for(i=0;i<n;i++)truth[j*n+i]=sin(0.13*(j+1)*i)+0.2*cos(0.17*(j+2)*i);
        for(i=0;i<n;i++)b[j]->value[i]=krow(truth+j*n,n,i);
    }
    if(policy==BLOCK){
        st=lis_wtime();
        TRY(lis_solve_block_pcg_diag(A,4,b,x,d,maxiter,1e-10,&steps,extra,rel));
        wall=lis_wtime()-st;
    }else{
        scalar.method="cg";TRY(session_open(&s,&scalar,FRESH,n,maxiter));
    }
    header();
    for(j=0;j<4;j++){
        if(policy==BLOCK){
            memset(&rep,0,sizeof(rep));rep.iterations=steps;rep.scalar_steps=extra[j];
            rep.attempts=1;rep.rebuilds=-1;rep.action=30;rep.wall=wall;
            rep.residual=physical(A,b[j],x[j]);
        }else TRY(solve(&s,A,b[j],x[j],1e-10,&rep));
        for(i=0;i<n;i++)err[i]=x[j]->value[i]-truth[j*n+i];
        e=norm(err,n)/fmax(1,norm(truth+j*n,n));
        if(!isfinite(e)||!isfinite(rep.residual)||e>1e-8||rep.residual>1.011e-10){rc=LIS_MAXITER;goto done;}
        row(p,j,0,A,&rep,1e-10,e,rep.residual);
    }
done:
    session_close(&s);
    for(j=0;j<4;j++){if(b[j])lis_vector_destroy(b[j]);if(x[j])lis_vector_destroy(x[j]);}
    if(d)lis_vector_destroy(d);
    if(A)lis_matrix_destroy(A);
    free(mem);return rc;
}
/* A native success is insufficient if the application equation or state
 * certificate fails. Keep this check identical for Ruiz and fallback. */
static int portfolio_certificate(LIS_MATRIX A,LIS_MATRIX K,LIS_VECTOR b,LIS_VECTOR rhs,
                                 LIS_VECTOR x,const double *truth,double *err,double *r,double *eq,double *e)
{
    LIS_INT i;
    *r=physical(A,b,x);*eq=physical(K,rhs,x);
    for(i=0;i<A->n;i++)err[i]=x->value[i]-truth[i];
    *e=norm(err,A->n)/fmax(1,norm(truth,A->n));
    /* Match the requested physical residual certificate without slack. */
    return isfinite(*r)&&isfinite(*eq)&&isfinite(*e)&&*r<=1e-10&&*eq<=1e-8&&*e<=1e-8;
}
static double portfolio_ratio(double mx,double mn)
{
    return mn>0?mx/mn:mx>0?HUGE_VAL:1.0;
}
#ifdef FEA_ADVANCED_TESTING
static int portfolio_reject_ruiz;
static int portfolio_rejected_action;
#endif
/* Application-owned budget across wrappers. Only a numerical stop may
 * escalate; configuration and allocation failures terminate. */
static LIS_INT portfolio_demo(const struct profile *p,LIS_INT n,int budget)
{
    LIS_MATRIX A=NULL,K=NULL;LIS_VECTOR b=NULL,x=NULL,rhs=NULL;
    struct report rep;LIS_RUIZ_REPORT ruiz;LIS_FALLBACK_REPORT fallback;
    LIS_FALLBACK_STAGE stages[]={
        {"-i fgmres -p jacobi -scale none -tol 1e-12 -restart 30",1},
        {"-i fgmres -p ilut -ilutp 1 -ilut_drop 0.001 -ilut_rate 4 -scale none -tol 1e-12 -restart 30",1}
    };
    double *mem=NULL,*truth,*err,st,e,eq,mx,mn,z,sc,ratio;
    LIS_INT rc,i,k,remaining,code,number;int step,severe;
#ifdef FEA_ADVANCED_TESTING
    int injected_rejection;
#endif
    char options[128];
    mem=calloc((size_t)2*n,sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    truth=mem;err=mem+n;
    TRY(matrix(n,0,NULL,0,&K));TRY(matrix(n,0,NULL,0,&A));
    TRY(lis_vector_duplicate(A,&b));TRY(lis_vector_duplicate(A,&x));TRY(lis_vector_duplicate(K,&rhs));header();
    for(step=0;step<4;step++){
        st=lis_wtime();severe=step%2;
#ifdef FEA_ADVANCED_TESTING
        injected_rejection=0;
#endif
        for(i=0;i<n;i++)truth[i]=1+0.2*sin(0.13*i+step);
        mx=0;mn=HUGE_VAL;
        for(i=0;i<n;i++){
            sc=severe?pow(10.0,-4+8.0*(i%13)/12.0):1;
            z=0;
            for(k=A->ptr[i];k<A->ptr[i+1];k++){
                A->value[k]=sc*K->value[k];
                z=fmax(z,fabs(A->value[k]));
            }
            mx=fmax(mx,z);mn=fmin(mn,z);
            rhs->value[i]=krow(truth,n,i);b->value[i]=sc*rhs->value[i];
        }
        TRY(lis_matrix_mark_values_changed(A));
        ratio=portfolio_ratio(mx,mn);
        remaining=budget;memset(&rep,0,sizeof(rep));rep.rebuilds=-1;
        code=LIS_MAXITER;
        if(ratio>1e6){
            number=remaining>1?remaining/2:remaining;
            snprintf(options,sizeof(options),"-i fgmres -p jacobi -scale none -tol 1e-13 -maxiter %d",(int)number);
            code=lis_solve_ruiz(A,b,x,0,80,0.01,1e-10,options,&ruiz);
            rep.reserved+=number;remaining-=number;rep.attempts++;rep.action=10;
            if(ruiz.iterations>0)rep.iterations+=ruiz.iterations;
            if(code!=LIS_SUCCESS&&code!=LIS_MAXITER&&code!=LIS_BREAKDOWN){rc=code;goto done;}
#ifdef FEA_ADVANCED_TESTING
            if(!code&&portfolio_reject_ruiz){x->value[0]+=1;portfolio_reject_ruiz=0;injected_rejection=1;}
#endif
            if(!code&&!portfolio_certificate(A,K,b,rhs,x,truth,err,&rep.residual,&eq,&e)){
                code=LIS_MAXITER;
                fprintf(stderr,"PORTFOLIO_RUIZ_CERTIFICATE_REJECTED\n");
            }
        }
        if(code!=LIS_SUCCESS&&remaining>0){
            rep.action=rep.attempts?21:20;
            stages[1].maxiter=remaining>1?remaining-1:1;
            code=lis_solve_fallback(A,b,x,2,stages,remaining,1e-10,&fallback);
            rep.reserved+=fallback.reserved_iterations;rep.attempts+=fallback.attempts;
            for(k=0;k<fallback.attempts;k++)if(fallback.attempt[k].iterations>0)rep.iterations+=fallback.attempt[k].iterations;
        }
        if(code){rc=code;goto done;}
        if(!portfolio_certificate(A,K,b,rhs,x,truth,err,&rep.residual,&eq,&e)||rep.reserved>budget){
            rc=LIS_MAXITER;goto done;
        }
#ifdef FEA_ADVANCED_TESTING
        if(injected_rejection)portfolio_rejected_action=rep.action;
#endif
        rep.wall=lis_wtime()-st;row(p,step,0,A,&rep,1e-10,e,eq);
    }
    rc=LIS_SUCCESS;
done:
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(rhs)lis_vector_destroy(rhs);
    if(A)lis_matrix_destroy(A);
    if(K)lis_matrix_destroy(K);
    free(mem);return rc;
}
