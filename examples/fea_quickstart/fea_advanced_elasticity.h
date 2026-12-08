/* Shared Q1 geometry, true nodal groups and constrained RBM. */
static LIS_INT elasticity_demo(const struct profile *p,int dim,int side,enum policy policy,int maxiter)
{
    LIS_MATRIX K=NULL,A=NULL;
    LIS_VECTOR b=NULL,x=NULL,rhs=NULL,sol=NULL,basis[FEA_RBM_MAX]={NULL};
    LIS_PRECON pc=NULL;struct session s={0};struct report rep;
    LIS_RUIZ_REPORT ruiz;
    LIS_INT *ids=NULL,rc,i,k,n,nodes,status;int step,g[3],a,j,grouped=p->model==GROUPED,robust=p->model==ELASTIC_ROBUST;
    int64_t *map=NULL;double *xyz=NULL,*q=NULL,*mem=NULL,*truth,*err,*scale,*load,st,e,eq;
    size_t rank=0;char options[160];
    nodes=side*side*(dim==3?side:1);n=nodes*dim;
    TRY(fea_q1_build(dim,side,nodes,&K));A=K;
    mem=calloc((size_t)4*n,sizeof(*mem));
    xyz=malloc((size_t)n*sizeof(*xyz));map=malloc((size_t)n*sizeof(*map));ids=malloc((size_t)n*sizeof(*ids));
    if(!mem||!xyz||!map||!ids){rc=LIS_OUT_OF_MEMORY;goto done;}
    truth=mem;err=truth+n;scale=err+n;load=scale+n;
    for(i=0;i<nodes;i++){
        fea_q1_coords(i,side,dim,g);
        for(a=0;a<dim;a++){
            xyz[i*dim+a]=(double)g[a]/(side-1);
            map[i*dim+a]=g[0]==0?-1:a*nodes+i;
            ids[a*nodes+i]=i;
        }
    }
    if(!robust){
        if(fea_rbm_build((size_t)n,(size_t)nodes,dim,xyz,map,&q,&rank)||rank!=(size_t)(dim==2?3:6)){
            rc=LIS_ERR_ILL_ARG;goto done;
        }
        TRY(session_open(&s,p,policy,n,maxiter));
        for(j=0;j<(int)rank;j++){
            TRY(lis_vector_duplicate(K,&basis[j]));
            for(i=0;i<n;i++)basis[j]->value[i]=q[(size_t)j*n+i];
        }
        TRY(lis_solver_set_amg_coarse_basis(s.solver,(LIS_INT)rank,basis));
    }else{
        /* Congruence D*K*D maintains SPD, by construction. The original
         * displacement is recovered with u=D*x and certified on K. */
        A=NULL;TRY(fea_q1_build(dim,side,nodes,&A));
        for(i=0;i<n;i++)scale[i]=pow(10.0,-2.0+4.0*(i%11)/10.0);
        for(i=0;i<n;i++)for(k=A->ptr[i];k<A->ptr[i+1];k++)
            A->value[k]*=scale[i]*scale[A->index[k]];
        TRY(lis_matrix_mark_values_changed(A));
        TRY(lis_vector_duplicate(K,&rhs));TRY(lis_vector_duplicate(K,&sol));
        snprintf(options,sizeof(options),"-i cg -p jacobi -scale none -maxiter %d -tol 1e-13",maxiter);
    }
    TRY(lis_vector_duplicate(A,&b));TRY(lis_vector_duplicate(A,&x));header();
    for(step=0;step<4;step++){
        st=lis_wtime();
        if(!grouped&&!robust&&step){
            for(i=0;i<n;i++)if(map[(i%nodes)*dim+i/nodes]>=0)
                for(k=K->ptr[i];k<K->ptr[i+1];k++)if(K->index[k]==i)
                    K->value[k]+=0.01*(1+0.5*sin(0.13*i+step));
            TRY(lis_matrix_mark_values_changed(K));
        }
        for(i=0;i<n;i++){
            fea_q1_coords(i%nodes,side,dim,g);
            truth[i]=g[0]==0?0:(1+0.1*(i/nodes)+0.02*step)*sin(0.13*g[0]+0.07*g[1]+0.03*g[2]);
        }
        for(i=0;i<n;i++){
            long double z=0;
            for(k=K->ptr[i];k<K->ptr[i+1];k++)z+=(long double)K->value[k]*truth[K->index[k]];
            load[i]=(double)z;b->value[i]=robust?scale[i]*load[i]:load[i];
        }
        if(grouped){
            memset(&rep,0,sizeof(rep));rep.action=-1;rep.attempts=1;
            if(pc&&policy==FRESH){s.solver->precon=NULL;lis_precon_destroy(pc);pc=NULL;}
            if(!pc){
                TRY(lis_solver_set_matrix(K,s.solver));
                TRY(lis_precon_create_mfamg_grouped(s.solver,nodes,ids,4,&pc));
                rep.rebuilds=1;
            }
            s.solver->precon=pc;
            TRY(lis_vector_set_all(0,x));TRY(lis_solve_kernel(A,b,x,s.solver,pc));
            TRY(lis_solver_get_status(s.solver,&status));if(status!=LIS_SUCCESS){rc=status;goto done;}
            TRY(lis_solver_get_iter(s.solver,&rep.iterations));
            rep.residual=physical(A,b,x);
        }else if(robust){
            memset(&rep,0,sizeof(rep));rep.action=10;rep.attempts=1;rep.reserved=maxiter;rep.rebuilds=-1;
            TRY(lis_solve_ruiz(A,b,x,1,80,0.01,1e-10,options,&ruiz));
            rep.iterations=ruiz.iterations;rep.residual=physical(A,b,x);
        }else TRY(solve(&s,A,b,x,1e-10,&rep));
        for(i=0;i<n;i++){
            double u=robust?scale[i]*x->value[i]:x->value[i];
            err[i]=u-truth[i];
            if(robust){rhs->value[i]=load[i];sol->value[i]=u;}
        }
        e=norm(err,n)/fmax(1,norm(truth,n));
        eq=robust?physical(K,rhs,sol):rep.residual;
        if(!isfinite(e)||!isfinite(eq)||!isfinite(rep.residual)||e>1e-7||eq>1e-8||rep.residual>1.011e-10){
            rc=LIS_MAXITER;goto done;
        }
        rep.wall=lis_wtime()-st;
        row(p,step,0,A,&rep,1e-10,e,eq);
    }
done:
    if(pc){s.solver->precon=NULL;lis_precon_destroy(pc);}
    session_close(&s);
    for(j=0;j<FEA_RBM_MAX;j++)if(basis[j])lis_vector_destroy(basis[j]);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(rhs)lis_vector_destroy(rhs);
    if(sol)lis_vector_destroy(sol);
    if(A&&A!=K)lis_matrix_destroy(A);
    if(K)lis_matrix_destroy(K);
    free(ids);free(map);free(xyz);free(q);free(mem);return rc;
}
