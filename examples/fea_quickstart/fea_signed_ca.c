#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "fea_signed_ca.h"
#include "fea_signed_normal.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#if defined(USE_MPI)||defined(_COMPLEX)||defined(USE_COMPLEX)||defined(_LONG__DOUBLE)||defined(_LONG__LONG)||defined(LIS_ENABLE_OPENCL)
#error "Requires non-MPI real FP64 int32 non-OpenCL LIS."
#endif
#define STEPS 4
typedef struct {
    LIS_MATRIX s,h;
    LIS_SOLVER inner;
    LIS_PRECON pc;
    LIS_VECTOR r,w,y,p[STEPS],q[STEPS];
    LIS_UNSIGNED_INT structure,values;
    unsigned long cycles,applications;
} context;
#define TRY(e) do{rc=(e);if(rc)goto done;}while(0)
static void release(context *c)
{
    if(!c)return;
    if(c->inner)c->inner->precon=NULL;
    if(c->pc)lis_precon_destroy(c->pc);
    if(c->inner)lis_solver_destroy(c->inner);
    if(c->r)lis_vector_destroy(c->r);
    if(c->w)lis_vector_destroy(c->w);
    if(c->y)lis_vector_destroy(c->y);
    for(int k=0;k<STEPS;k++){
        if(c->p[k])lis_vector_destroy(c->p[k]);
        if(c->q[k])lis_vector_destroy(c->q[k]);
    }
    if(c->h)lis_matrix_destroy(c->h);
    free(c);
}
static LIS_INT create(LIS_SOLVER s,LIS_PRECON pc)
{
    context *c=NULL;fsr_csr h={0};LIS_INT rc=LIS_ERR_ILL_ARG;
    LIS_INT *p=NULL,*j=NULL;LIS_SCALAR *a=NULL;
    if(!s||!pc||!s->A||s->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGCRODR||
       s->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE||s->options[LIS_OPTIONS_ADDS]||
       s->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE||
       s->precon_half_mode!=LIS_PRECON_HALF_OFF||s->A->matrix_type!=LIS_MATRIX_CSR||
       s->A->is_splited||s->A->is_scaled||s->A->nprocs!=1||s->A->n!=s->A->gn||
       s->A->n!=s->A->np||s->A->n<=0||s->A->precision!=LIS_PRECISION_DOUBLE||
       !s->amg_coarse_basis||s->amg_coarse_basis_dim<1||s->amg_coarse_basis_dim>16||
       !s->mfamg_contact_partition||s->mfamg_contact_partition_n!=s->A->n)return rc;
    for(int k=0;k<s->amg_coarse_basis_dim;k++){
        LIS_VECTOR v=s->amg_coarse_basis[k];
        if(!v||v->n!=s->A->n||v->gn!=s->A->gn||!v->value)return rc;
        for(int i=0;i<v->n;i++)if(!isfinite(v->value[i]))return rc;
    }
    c=calloc(1,sizeof *c);if(!c)return LIS_OUT_OF_MEMORY;
    c->s=s->A;
    TRY(lis_matrix_get_generation(c->s,&c->structure,&c->values));
    fsr_csr view={c->s->n,c->s->nnz,c->s->ptr,c->s->index,c->s->value};
    int err=fsn_build(&view,&h);
    if(err){rc=err==2?LIS_OUT_OF_MEMORY:LIS_ERR_ILL_ARG;goto done;}
    TRY(lis_matrix_create(LIS_COMM_WORLD,&c->h));TRY(lis_matrix_set_size(c->h,0,h.n));
    TRY(lis_matrix_malloc_csr(h.n,h.nnz,&p,&j,&a));
    memcpy(p,h.p,((size_t)h.n+1)*sizeof *p);memcpy(j,h.j,(size_t)h.nnz*sizeof *j);memcpy(a,h.a,(size_t)h.nnz*sizeof *a);
    TRY(lis_matrix_set_csr(h.nnz,p,j,a,c->h));p=NULL;j=NULL;a=NULL;
    TRY(lis_matrix_assemble(c->h));fsr_csr_free(&h);
    TRY(lis_solver_create(&c->inner));
    TRY(lis_solver_set_option("-i fgmres -p ca-mfamg -scale none -mfamg_fine_agg_factor 2 -mfamg_vcycle_smooth_steps 2 -mfamg_block_size 1",c->inner));
    TRY(lis_solver_set_amg_coarse_basis(c->inner,s->amg_coarse_basis_dim,s->amg_coarse_basis));
    TRY(lis_solver_set_mfamg_contact_partition(c->inner,c->s->n,s->mfamg_contact_partition));
    TRY(lis_solver_set_matrix(c->h,c->inner));TRY(lis_precon_create(c->inner,&c->pc));c->inner->precon=c->pc;
    TRY(lis_vector_duplicate(c->s,&c->r));TRY(lis_vector_duplicate(c->s,&c->w));TRY(lis_vector_duplicate(c->s,&c->y));
    for(int k=0;k<STEPS;k++){TRY(lis_vector_duplicate(c->s,&c->p[k]));TRY(lis_vector_duplicate(c->s,&c->q[k]));}
    TRY(lis_precon_set_user_data(pc,c));c=NULL;
done:
    if(p)lis_free(p);
    if(j)lis_free(j);
    if(a)lis_free(a);
    fsr_csr_free(&h);release(c);return rc;
}
static LIS_INT destroy(LIS_PRECON pc)
{
    void *data=NULL;LIS_INT rc=lis_precon_get_user_data(pc,&data);
    if(rc)return rc;
    release(data);return lis_precon_set_user_data(pc,NULL);
}
static LIS_INT apply(LIS_SOLVER s,LIS_VECTOR b,LIS_VECTOR x)
{
    void *data=NULL;context *c;LIS_INT rc;LIS_UNSIGNED_INT st,va;double n0,nr;
    if(!s||!s->precon||!b||!x||!b->value||!x->value)return LIS_ERR_ILL_ARG;
    TRY(lis_precon_get_user_data(s->precon,&data));c=data;
    if(!c||s->A!=c->s||s->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGCRODR||
       b->n!=c->s->n||x->n!=c->s->n||b->gn!=c->s->gn||x->gn!=c->s->gn||
       b->precision!=LIS_PRECISION_DOUBLE||x->precision!=LIS_PRECISION_DOUBLE)return LIS_ERR_ILL_ARG;
    TRY(lis_matrix_get_generation(c->s,&st,&va));
    if(st!=c->structure||va!=c->values)return LIS_ERR_ILL_ARG;
    for(int i=0;i<b->n;i++)if(!isfinite(b->value[i]))return LIS_BREAKDOWN;
    TRY(lis_vector_copy(b,c->r));TRY(lis_vector_set_all(0,c->y));
    TRY(lis_vector_nrm2(c->r,&n0));if(!isfinite(n0)){rc=LIS_BREAKDOWN;goto done;}
    if(n0>0){
        for(int k=0;k<STEPS;k++){
            double raw,alpha;
            TRY(lis_matvec(c->s,c->r,c->w));
            TRY(lis_vector_set_all(0,c->p[k]));
            TRY(lis_psolve(c->inner,c->w,c->p[k]));c->cycles++;
            TRY(lis_matvec(c->s,c->p[k],c->q[k]));TRY(lis_vector_nrm2(c->q[k],&raw));
            if(!isfinite(raw)){rc=LIS_BREAKDOWN;goto done;}
            /* Orthogonalize the images and apply the same transforms to directions. */
            for(int pass=0;pass<2;pass++)for(int j=0;j<k;j++){
                TRY(lis_vector_dot(c->q[j],c->q[k],&alpha));
                TRY(lis_vector_axpy(-alpha,c->q[j],c->q[k]));TRY(lis_vector_axpy(-alpha,c->p[j],c->p[k]));
            }
            TRY(lis_vector_nrm2(c->q[k],&nr));if(!isfinite(nr)){rc=LIS_BREAKDOWN;goto done;}
            if(nr<=1e-14*fmax(n0,raw))break;
            TRY(lis_vector_scale(1/nr,c->q[k]));TRY(lis_vector_scale(1/nr,c->p[k]));
            TRY(lis_vector_dot(c->q[k],c->r,&alpha));if(!isfinite(alpha)){rc=LIS_BREAKDOWN;goto done;}
            TRY(lis_vector_axpy(alpha,c->p[k],c->y));TRY(lis_vector_axpy(-alpha,c->q[k],c->r));
            TRY(lis_vector_nrm2(c->r,&nr));if(!isfinite(nr)){rc=LIS_BREAKDOWN;goto done;}
            if(nr<=.3*n0)break;
        }
        /* Independent signed residual before publication, not H residual. */
        TRY(lis_matvec(c->s,c->y,c->w));
        for(int i=0;i<b->n;i++){
            if(!isfinite(c->y->value[i])||!isfinite(c->w->value[i]))return LIS_BREAKDOWN;
            c->r->value[i]=b->value[i]-c->w->value[i];
        }
        TRY(lis_vector_nrm2(c->r,&nr));if(!isfinite(nr)||!(nr<n0)){rc=LIS_BREAKDOWN;goto done;}
    }
    /* Alias-safe publication, no output changes on earlier failures. */
    memcpy(x->value,c->y->value,(size_t)b->n*sizeof *x->value);c->applications++;rc=LIS_SUCCESS;
done:return rc;
}
LIS_INT fsca_register(void){return lis_precon_register_ex("signedca",create,apply,NULL,destroy);}
LIS_INT fsca_info(LIS_PRECON pc,int *normal_nnz,unsigned long *cycles,unsigned long *applications)
{
    void *data=NULL;if(!normal_nnz||!cycles||!applications)return LIS_ERR_ILL_ARG;
    LIS_INT rc=lis_precon_get_user_data(pc,&data);context *c=data;if(rc)return rc;if(!c)return LIS_ERR_ILL_ARG;
    *normal_nnz=c->h->nnz;*cycles=c->cycles;*applications=c->applications;return LIS_SUCCESS;
}
