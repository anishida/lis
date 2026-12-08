/* Optional application-side FEA helpers; follows the LIS BSD license.
 * No LIS dependency, no installed ABI change. C99.
 */
#ifndef FEA_RBM_H
#define FEA_RBM_H
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

#define FEA_RBM_MAX 6
/* Return codes: 0 success, 1 invalid argument, 2 allocation failure.
 * xyz: nnodes*dim coordinates, row: same shape; -1 means eliminated DOF.
 * Remaining unmapped equations (e.g. multipliers) receive zero.
 * On success *basis owns a mode-major allocation of up to 6*n doubles.
 * The caller frees it. Rank-zero is valid. Outputs cleared on failure.
 * Only translational nodal DOFs; no shell/beam rotations or MPC transform.
 */
static int fea_rbm_build(size_t n, size_t nnodes, int dim,
                         const double *xyz, const int64_t *row,
                         double **basis, size_t *rank)
{
    size_t i,j,k,m,d,slots,r=0;
    double lo[3],hi[3],center[3],scale=0.0,*q=NULL;
    unsigned char *seen=NULL;
    if(!basis || !rank) return 1;
    *basis=NULL; *rank=0;
    if(!n || !nnodes || (dim!=2 && dim!=3) || !xyz || !row ||
       nnodes>SIZE_MAX/(size_t)dim ||
       n>SIZE_MAX/(FEA_RBM_MAX*sizeof(double))) return 1;
    d=(size_t)dim; slots=nnodes*d;
    for(j=0;j<d;j++){
        lo[j]=hi[j]=xyz[j];
        if(!isfinite(xyz[j])) return 1;
    }
    seen=calloc(n,1);
    if(!seen) return 2;
    for(i=0;i<slots;i++){
        double x=xyz[i];
        j=i%d;
        if(!isfinite(x) || row[i]<-1 ||
           (row[i]>=0 && ((uint64_t)row[i]>=n || seen[(size_t)row[i]]))){
            free(seen); return 1;
        }
        if(row[i]>=0) seen[(size_t)row[i]]=1;
        if(x<lo[j]) lo[j]=x;
        if(x>hi[j]) hi[j]=x;
    }
    free(seen);
    /* Midpoint and common coordinate scale prevent overflow and improve
       independence of translations and rotations on shifted meshes. */
    for(j=0;j<d;j++){
        center[j]=0.5*lo[j]+0.5*hi[j];
        scale=fmax(scale,fmax(fabs(lo[j]-center[j]),fabs(hi[j]-center[j])));
    }
    if(!isfinite(scale)) return 1;
    if(scale==0.0) scale=1.0;
    m=(dim==2)?3:6;
    q=calloc(m*n,sizeof(*q));
    if(!q) return 2;
    for(k=0;k<m;k++){
        double *v=q+r*n, initial=0.0, norm=0.0;
        size_t pass,t;
        for(i=0;i<n;i++) v[i]=0.0;
        for(i=0;i<nnodes;i++){
            double x=(xyz[i*d]-center[0])/scale;
            double y=(xyz[i*d+1]-center[1])/scale;
            double z=dim==3?(xyz[i*d+2]-center[2])/scale:0.0;
            double u[3]={0.0,0.0,0.0};
            if(k<d) u[k]=1.0;
            else if(dim==2 || k==5){u[0]=-y; u[1]=x;}
            else if(k==3){u[1]=-z;u[2]=y;}
            else {u[0]=z;u[2]=-x;}
            for(j=0;j<d;j++) if(row[i*d+j]>=0)
                v[(size_t)row[i*d+j]]=u[j];
        }
        for(i=0;i<n;i++) initial+=v[i]*v[i];
        if(initial==0.0) continue;
        for(pass=0;pass<2;pass++) for(t=0;t<r;t++){
            double dot=0.0,*w=q+t*n;
            for(i=0;i<n;i++) dot+=w[i]*v[i];
            for(i=0;i<n;i++) v[i]-=dot*w[i];
        }
        for(i=0;i<n;i++) norm+=v[i]*v[i];
        /* Relative rank filter; no regularization of dependent modes. */
        if(norm<=1e-20*initial) continue;
        if(!isfinite(norm)){free(q);return 1;}
        norm=sqrt(norm);
        for(i=0;i<n;i++) v[i]/=norm;
        r++;
    }
    if(!r){free(q);q=NULL;}
    *basis=q; *rank=r;
    return 0;
}
#endif
