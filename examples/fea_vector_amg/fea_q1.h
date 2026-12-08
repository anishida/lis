#ifndef LIS_FEA_Q1_H
#define LIS_FEA_Q1_H
/* Shared structured Q1 elasticity fixture (LIS BSD license). */
#include "lis.h"
#include <math.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>

static void fea_q1_coords(int i,int side,int dim,int p[3])
{
    p[0]=i%side; i/=side; p[1]=i%side;
    p[2]=dim==3?i/side:0;
}
static int fea_q1_node(const int p[3],int side)
{
    return p[0]+side*(p[1]+side*p[2]);
}
static int fea_q1_valid(const int p[3],int side,int dim)
{
    return p[0]>=0 && p[0]<side && p[1]>=0 && p[1]<side &&
           (dim==2 ? p[2]==0 : p[2]>=0 && p[2]<side);
}
static void fea_q1_local_stiffness(int dim,double K[24][24])
{
    int corners=1<<dim,q,i,j,a,b,d,e;
    double x[3],grad[8][3],dot,g,w=1.0/corners;
    memset(K,0,24*24*sizeof(double));
    for(q=0;q<corners;q++){
        for(d=0;d<dim;d++)x[d]=0.5+((q>>d)&1?1:-1)*0.5/sqrt(3.0);
        for(i=0;i<corners;i++)
            for(d=0;d<dim;d++){
                g=(i>>d)&1?1.0:-1.0;
                for(e=0;e<dim;e++)if(e!=d)g*=((i>>e)&1)?x[e]:1-x[e];
                grad[i][d]=g;
            }
        for(i=0;i<corners;i++)for(j=0;j<corners;j++){
            dot=0;
            for(d=0;d<dim;d++)dot+=grad[i][d]*grad[j][d];
            for(a=0;a<dim;a++)for(b=0;b<dim;b++)
                K[i*dim+a][j*dim+b]+=w*(grad[i][a]*grad[j][b]
                      +(a==b?dot:0.0)+grad[i][b]*grad[j][a]);
        }
    }
}

/* Count only actual in-domain stencil positions. Keep structural zero
 * entries to avoid numerical sparsification and retain sorted full CSR. */
static LIS_INT fea_q1_build(int dim,int side,int nodes,LIS_MATRIX *out)
{
    LIS_MATRIX A=NULL;
    LIS_INT *ptr=NULL,*idx=NULL,rc=LIS_ERR_ILL_ARG,k=0;
    LIS_SCALAR *val=NULL;
    int n=dim*nodes,p[3],t[3],origin[3],a,b,c,d,e,i,j,dx,dy,dz,zlo,zhi,slot;
    int corners=1<<dim;
    int64_t total=0;
    double K[24][24],v[3][27];
    *out=NULL;
    zlo=dim==3?-1:0;zhi=dim==3?1:0;
    for(i=0;i<nodes;i++){
        fea_q1_coords(i,side,dim,p);
        if(p[0]==0){total+=dim;continue;}
        for(dz=zlo;dz<=zhi;dz++)for(dy=-1;dy<=1;dy++)for(dx=-1;dx<=1;dx++){
            t[0]=p[0]+dx;t[1]=p[1]+dy;t[2]=p[2]+dz;
            if(fea_q1_valid(t,side,dim)&&t[0]>0)total+=(int64_t)dim*dim;
        }
    }
    if(total<=0||total>=INT_MAX)return LIS_OUT_OF_MEMORY;
    if((rc=lis_matrix_create(LIS_COMM_WORLD,&A)) ||
       (rc=lis_matrix_set_size(A,0,n)) ||
       (rc=lis_matrix_malloc_csr(n,(LIS_INT)total,&ptr,&idx,&val)))goto done;
    fea_q1_local_stiffness(dim,K);
    for(c=0;c<dim;c++)for(i=0;i<nodes;i++){
        j=c*nodes+i;ptr[j]=k;fea_q1_coords(i,side,dim,p);
        if(p[0]==0){idx[k]=j;val[k++]=1.0;continue;}
        memset(v,0,sizeof(v));
        /* Each fea_q1_valid incident element contributes one row of its exact
         * 2^dim-point Gauss-integrated local elasticity stiffness. */
        for(a=0;a<corners;a++){
            for(e=0;e<3;e++)origin[e]=p[e]-((a>>e)&1);
            if(!fea_q1_valid(origin,side-1,dim))continue;
            for(b=0;b<corners;b++){
                dx=((b>>0)&1)-((a>>0)&1);
                dy=((b>>1)&1)-((a>>1)&1);
                dz=((b>>2)&1)-((a>>2)&1);
                slot=dx+1+3*(dy+1)+9*(dz+1);
                for(d=0;d<dim;d++)v[d][slot]+=K[a*dim+c][b*dim+d];
            }
        }
        for(d=0;d<dim;d++)for(dz=zlo;dz<=zhi;dz++)for(dy=-1;dy<=1;dy++)for(dx=-1;dx<=1;dx++){
            t[0]=p[0]+dx;t[1]=p[1]+dy;t[2]=p[2]+dz;
            if(!fea_q1_valid(t,side,dim)||t[0]==0)continue;
            if(k>=total){rc=LIS_ERR_ILL_ARG;goto done;}
            idx[k]=d*nodes+fea_q1_node(t,side);
            val[k++]=v[d][dx+1+3*(dy+1)+9*(dz+1)];
        }
    }
    ptr[n]=k;
    if(k!=total){rc=LIS_ERR_ILL_ARG;goto done;}
    rc=lis_matrix_set_csr(k,ptr,idx,val,A);if(rc)goto done;
    ptr=NULL;idx=NULL;val=NULL;
    rc=lis_matrix_assemble(A);if(rc)goto done;
    A->is_sorted=LIS_TRUE;*out=A;A=NULL;
done:
    if(ptr)lis_free(ptr);
    if(idx)lis_free(idx);
    if(val)lis_free(val);
    if(A)lis_matrix_destroy(A);
    return rc;
}

#endif
