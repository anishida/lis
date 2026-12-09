/* Runtime capabilities, host layout and device selection.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* Language versions are not inferred from the runtime's version string.
 * OpenCL 3.x reports a list; 1.2/2.x use the legacy compiler version query.
 * The patch revision of the specification is not a -cl-std argument.
 */
#define LIS_CL_C12 1u
#define LIS_CL_C20 2u
#define LIS_CL_C30 4u
#define LIS_CL_C31 8u

typedef struct {
    cl_device_id device;
    int api_version;
    int c_version;
} lis_opencl_device;

static unsigned lis_opencl_language_bit(unsigned major, unsigned minor)
{
    if (major == 3 && minor == 1) return LIS_CL_C31;
    if (major == 3 && minor == 0) return LIS_CL_C30;
    if (major == 2 && minor == 0) return LIS_CL_C20;
    if (major == 1 && minor == 2) return LIS_CL_C12;
    return 0;
}

static int lis_opencl_choose_language(unsigned mask, int minimum)
{
    if ((mask & LIS_CL_C31) && minimum <= 310) return 310;
    if ((mask & LIS_CL_C30) && minimum <= 300) return 300;
    if ((mask & LIS_CL_C20) && minimum <= 200) return 200;
    if ((mask & LIS_CL_C12) && minimum <= 120) return 120;
    return 0;
}

static int lis_opencl_minimum(void)
{
    const char *v = getenv("LIS_OPENCL_MIN_VERSION");
    if (!v || !strcmp(v, "auto") || !strcmp(v, "1.2")) return 120;
    if (!strcmp(v, "2.0")) return 200;
    if (!strcmp(v, "3.0")) return 300;
    if (!strcmp(v, "3.1")) return 310;
    return 0; /* Invalid policy must not silently enable a legacy device. */
}

static int lis_opencl_verbose(void)
{
    const char *v = getenv("LIS_OPENCL_VERBOSE");
    return v && !strcmp(v, "1");
}

/* Generic host-staged SpMV is not the resident solver. Keep the costly
 * path explicitly opt-in, and never create a one-shot production context
 * outside a solve. The software-device CI build retains its old probe. */
static inline int lis_opencl_generic_allowed(int scoped,int cpu_only,
    const char *policy,int multi,int software_test)
{
    if(cpu_only) return 0;
    if(software_test) return 1;
    return scoped && (multi || (policy && !strcmp(policy,"1")));
}

/* Capability first, then reported compute units only as a tie-breaker.
 * CU counts are not comparable performance measurements across vendors. */
static inline int lis_opencl_device_better(int language,int api,cl_uint cu,
    int old_language,int old_api,cl_uint old_cu)
{
    return language>old_language || (language==old_language &&
        (api>old_api || (api==old_api && cu>old_cu)));
}

static const char *lis_opencl_build_option(int version)
{
    switch (version) {
    case 310: return "-cl-std=CL3.1";
    case 300: return "-cl-std=CL3.0";
    case 200: return "-cl-std=CL2.0";
    case 120: return "-cl-std=CL1.2";
    default: return NULL;
    }
}

static int lis_opencl_version_string(const lis_cl_api *cl, cl_device_id device, cl_device_info key)
{
    size_t bytes = 0;
    char *value;
    unsigned major, minor;
    int result = 0;
    if (cl->clGetDeviceInfo(device, key, 0, NULL, &bytes) != CL_SUCCESS || !bytes)
        return 0;
    value = malloc(bytes);
    if (!value) return 0;
    if (cl->clGetDeviceInfo(device, key, bytes, value, NULL) == CL_SUCCESS &&
        value[bytes-1] == '\0' &&
        sscanf(value, key == CL_DEVICE_VERSION ? "OpenCL %u.%u" :
               "OpenCL C %u.%u", &major, &minor) == 2 &&
        major <= 99 && minor <= 9)
        result = (int)(100 * major + 10 * minor);
    free(value);
    return result;
}

static int lis_opencl_api_version(const lis_cl_api *cl, cl_device_id device)
{
    cl_version version = 0;
    int text = lis_opencl_version_string(cl, device, CL_DEVICE_VERSION);
    /* The numeric query was introduced in 3.0 (or extended versioning).
     * Legacy runtimes may return success with an unrelated integer.
     * Prefer their required version string; never promote an inconsistent
     * numeric report above the version advertised in that string. */
    if (text > 0 && text < 300) return text;
    if (cl->clGetDeviceInfo(device, CL_DEVICE_NUMERIC_VERSION, sizeof(version),
                        &version, NULL) == CL_SUCCESS) {
        unsigned major=CL_VERSION_MAJOR(version), minor=CL_VERSION_MINOR(version);
        if (major>=3 && major<=99 && minor<=9) {
            int numeric=(int)(100*major+10*minor);
            if (!text || numeric==text) return numeric;
        }
    }
    return text;
}

static unsigned lis_opencl_languages(const lis_cl_api *cl, cl_device_id device, int api)
{
    unsigned mask = 0;
    size_t bytes = 0, i;
    cl_name_version *versions;
    int legacy;
    if (api >= 300) {
        if (cl->clGetDeviceInfo(device, CL_DEVICE_OPENCL_C_ALL_VERSIONS,
                            0, NULL, &bytes) != CL_SUCCESS || !bytes ||
            bytes % sizeof(*versions) != 0)
            return 0;
        versions = malloc(bytes);
        if (!versions) return 0;
        if (cl->clGetDeviceInfo(device, CL_DEVICE_OPENCL_C_ALL_VERSIONS,
                            bytes, versions, NULL) == CL_SUCCESS) {
            for (i = 0; i < bytes / sizeof(*versions); ++i) {
                if (strncmp(versions[i].name, "OpenCL C",
                            sizeof(versions[i].name)) == 0)
                    mask |= lis_opencl_language_bit(
                        CL_VERSION_MAJOR(versions[i].version),
                        CL_VERSION_MINOR(versions[i].version));
            }
        }
        free(versions);
        return mask;
    }
    legacy = lis_opencl_version_string(cl, device, CL_DEVICE_OPENCL_C_VERSION);
    if (legacy >= 120) mask |= LIS_CL_C12;
    if (legacy >= 200) mask |= LIS_CL_C20;
    return mask;
}

/* Explicit ordinal among compatible devices in ICD enumeration order.
 * No MPI calls or collectives: ranks can set this independently. */
static int lis_opencl_device_ordinal(long *ordinal)
{
    const char *v=getenv("LIS_OPENCL_DEVICE");
    char *end;
    *ordinal=-1;
    if(!v || !strcmp(v,"auto")) return 1;
    if(!strcmp(v,"local-rank")) {
        v=getenv("OMPI_COMM_WORLD_LOCAL_RANK");
        if(!v) v=getenv("MPI_LOCALRANKID");
        if(!v) v=getenv("SLURM_LOCALID");
    }
    if(!v || *v<'0' || *v>'9') return 0;
    errno=0;
    *ordinal=strtol(v,&end,10);
    return !errno && !*end && *ordinal>=0;
}

/* Buffer uploads copy native scalar/index bytes. Reject unsupported host
 * layouts and devices of opposite endianness instead of silently
 * interpreting CSR indices or packed factors incorrectly. */
static inline int lis_opencl_host_layout(cl_bool *little)
{
    uint32_t marker=UINT32_C(0x01020304);
    uint64_t bits=0;
    double one=1.0;
    unsigned char bytes[4];
    if(CHAR_BIT!=8 || sizeof(int)!=sizeof(cl_int) || sizeof(int)!=4 ||
       sizeof(double)!=sizeof(cl_double) || sizeof(double)!=8 ||
       FLT_RADIX!=2 || DBL_MANT_DIG!=53 || DBL_MAX_EXP!=1024) return 0;
    memcpy(bytes,&marker,sizeof(bytes));
    memcpy(&bits,&one,sizeof(bits));
    if(bits!=UINT64_C(0x3ff0000000000000)) return 0;
    if(bytes[0]==4 && bytes[1]==3 && bytes[2]==2 && bytes[3]==1)
        *little=CL_TRUE;
    else if(bytes[0]==1 && bytes[1]==2 && bytes[2]==3 && bytes[3]==4)
        *little=CL_FALSE;
    else return 0;
    return 1;
}

/* Check allocation sizes before multiplying, without assuming the width of
 * size_t relative to cl_uint. Leave the output unchanged on overflow. */
static inline int lis_opencl_size_mul(uintmax_t count,size_t item_bytes,size_t *bytes)
{
    if(!bytes || (item_bytes && count>SIZE_MAX/item_bytes)) return 0;
    *bytes=item_bytes?(size_t)count*item_bytes:0;
    return 1;
}

static lis_opencl_device lis_opencl_select_gpu_ordinal(const lis_cl_api *cl,long requested)
{
    cl_uint np = 0, nd = 0, i, j, selected_cu=0;
    size_t bytes;
    cl_platform_id *platforms = NULL;
    cl_device_id *devices = NULL;
    lis_opencl_device selected = {0};
    /* CI-only build flag: use a CPU OpenCL device to exercise actual kernels
     * on hosted runners. Production builds always select a GPU. */
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
    const cl_device_type device_type = CL_DEVICE_TYPE_CPU;
#else
    const cl_device_type device_type = CL_DEVICE_TYPE_GPU;
#endif
    cl_device_fp_config fp64;
    cl_bool available, compiler, host_little, device_little;
    int minimum = lis_opencl_minimum(), api, language;
    long ordinal, seen=0;
    if (!cl->handle || !lis_opencl_host_layout(&host_little)) return selected;
    ordinal=requested;
    if (requested==-2 && !lis_opencl_device_ordinal(&ordinal)) {
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid device selection\n");
        return selected;
    }
    if (!minimum) {
        if (lis_opencl_verbose())
            fprintf(stderr, "LIS OpenCL: invalid LIS_OPENCL_MIN_VERSION\n");
        return selected;
    }
    if (cl->clGetPlatformIDs(0, NULL, &np) != CL_SUCCESS || !np)
        return selected;
    if (!lis_opencl_size_mul(np,sizeof(*platforms),&bytes))
        return selected;
    platforms = malloc(bytes);
    if (!platforms)
        return selected;
    if (cl->clGetPlatformIDs(np, platforms, NULL) != CL_SUCCESS)
        goto done;

    for (i = 0; i < np; ++i) {
        if (cl->clGetDeviceIDs(platforms[i], device_type, 0,
                           NULL, &nd) != CL_SUCCESS || !nd)
            continue;
        if (!lis_opencl_size_mul(nd,sizeof(*devices),&bytes))
            continue;
        devices = malloc(bytes);
        if (!devices)
            break;
        if (cl->clGetDeviceIDs(platforms[i], device_type,
                           nd, devices, NULL) == CL_SUCCESS) {
            for (j = 0; j < nd; ++j) {
                if (cl->clGetDeviceInfo(devices[j], CL_DEVICE_AVAILABLE,
                                    sizeof(available), &available, NULL) != CL_SUCCESS ||
                    !available ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_COMPILER_AVAILABLE,
                                    sizeof(compiler), &compiler, NULL) != CL_SUCCESS ||
                    !compiler ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_DOUBLE_FP_CONFIG,
                                    sizeof(fp64), &fp64, NULL) != CL_SUCCESS || !fp64 ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_ENDIAN_LITTLE,
                                    sizeof(device_little), &device_little, NULL) != CL_SUCCESS ||
                    device_little!=host_little)
                    continue;
                api = lis_opencl_api_version(cl, devices[j]);
                if (api < minimum) continue;
                language = lis_opencl_choose_language(
                    lis_opencl_languages(cl, devices[j], api), minimum);
                if (!language) continue;
                if (ordinal>=0) {
                    if (seen==ordinal) {
                        selected.device=devices[j];
                        selected.api_version=api;
                        selected.c_version=language;
                        free(devices);
                        devices=NULL;
                        goto done;
                    }
                    if(seen<LONG_MAX) ++seen;
                    continue;
                }
                {
                    cl_uint cu=0;
                    if(cl->clGetDeviceInfo(devices[j],CL_DEVICE_MAX_COMPUTE_UNITS,
                        sizeof(cu),&cu,NULL)!=CL_SUCCESS) cu=0;
                    if(lis_opencl_device_better(language,api,cu,
                        selected.c_version,selected.api_version,selected_cu)) {
                        selected.device=devices[j];
                        selected.api_version=api;
                        selected.c_version=language;
                        selected_cu=cu;
                    }
                }
            }
        }
        free(devices);
        devices = NULL;
    }
done:
    free(platforms);
    return selected;
}

static lis_opencl_device lis_opencl_select_gpu(const lis_cl_api *cl)
{
    return lis_opencl_select_gpu_ordinal(cl,-2);
}

