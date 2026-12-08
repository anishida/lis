/* Regression assertions include required calls: keep them active with -DNDEBUG. */
#undef NDEBUG
/* Include the application with test-only fault injection, not the library. */
#define FEA_ARC_TESTING 1
#define main arc_driver_main
#include "fea_arc_length.c"
#undef main
#include <assert.h>
#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
static void guards(int model)
{
    struct config c={16,18,500,12,0,0,model,1,0,0.10,0.0005,0.15,1.0};
    struct work w={0};struct border_pc pc;double z[17]={0},t[17]={0};
    long long apps=0;long double di,load;int i,k;LIS_INT rc;
    assert(!open_work(&w,&c));
    {double previous[17]={0},forward[17]={0},reverse[17]={0},orthogonal[17]={0};
     previous[16]=1;forward[16]=0.1;reverse[16]=-0.1;orthogonal[0]=1;
     assert(branch_direction(&c,forward,previous));
     assert(!branch_direction(&c,reverse,previous));
     assert(!branch_direction(&c,orthogonal,previous));}
    t[16]=1;fill_tangent(w.A,&c,z,t,1);
    assert(!pc_setup(&pc,w.A,&apps));
    assert(!lis_vector_set_all(1,w.b));assert(!pc_apply(0,w.b,w.x,&pc));assert(apps==1);
    /* Reject the leaf pivot in both arrowhead and network storage. */
    i=1;leaf(w.A,i,&di,&load);
    for(k=w.A->ptr[i];k<w.A->ptr[i+1];k++)if(w.A->index[k]==i)w.A->value[k]-=(double)di;
    rc=pc_setup(&pc,w.A,&apps);assert(rc==LIS_BREAKDOWN&&apps==1);
    fill_tangent(w.A,&c,z,t,1);
    for(k=w.A->ptr[c.n];k<w.A->ptr[c.n+1];k++)w.A->value[k]=0;
    assert(pc_setup(&pc,w.A,&apps)==LIS_BREAKDOWN&&apps==1);
    fill_tangent(w.A,&c,z,t,1);assert(!pc_setup(&pc,w.A,&apps));
    assert(!lis_vector_set_all(0,w.b));w.b->value[1]=NAN;
    assert(pc_apply(0,w.b,w.x,&pc)==LIS_BREAKDOWN&&apps==1);
    close_work(&w);
}
int main(int argc,char **argv)
{
    struct config c={64,4,500,12,0,0,4,1,0,0.06,0.0005,0.08,1.0};
    int ac=1;char *av[]={argv[0],NULL},**args=av;LIS_INT rc=0;
    if(sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8||LDBL_MANT_DIG<64){puts("ARC_PC_GUARDS SKIP: unsupported configuration");return 77;}
    if(argc>2)return 2;
    if(argc==2){
        if(!strcmp(argv[1],"setup"))test_fault=ARC_FAULT_SETUP;
        else if(!strcmp(argv[1],"callback"))test_fault=ARC_FAULT_CALLBACK;
        else if(!strcmp(argv[1],"trial"))test_fault=ARC_FAULT_TRIAL;
        else return 2;
    }
    assert(!lis_initialize(&ac,&args));
    if(argc==1){guards(2);guards(4);puts("ARC_PC_GUARDS arrowhead/network zero pivot, singular border, nonfinite callback PASS");}
    else{rc=run(&c);assert(test_fired==1);assert(!test_callback_pending);}
    lis_finalize();return rc?1:0;
}
#else
int main(void){return 77;}
#endif
