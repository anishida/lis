noinst_LTLIBRARIES = libmatvec.la
libmatvec_la_SOURCES = lis_matvec.c \
lis_matvec_bsc.c \
lis_matvec_bsr.c \
lis_matvec_csc.c \
lis_matvec_coo.c \
lis_matvec_csr.c \
lis_opencl_fp32_backend.c \
lis_matvec_dia.c \
lis_matvec_dns.c \
lis_matvec_ell.c \
lis_matvec_jad.c \
lis_matvec_msr.c \
lis_matvec_vbr.c


AM_CFLAGS = -I$(top_srcdir)/include
CLEANFILES = *.il

PPF77COMPILE = $(F77) $(AMDEFS) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) \
	$(AM_CPPFLAGS) $(CPPFLAGS) $(AM_FFLAGS) $(FFLAGS)
LTPPF77COMPILE = $(LIBTOOL) --mode=compile --tag=F77 $(F77) $(AMDEFS) $(DEFS) \
	$(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(CPPFLAGS) \
	$(AM_FFLAGS) $(FFLAGS)
COMPILE = $(CC) $(AMDEFS) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) \
	$(CPPFLAGS) $(AM_CFLAGS) $(CFLAGS)
LTCOMPILE = $(LIBTOOL) --mode=compile --tag=CC $(CC) $(AMDEFS) $(DEFS) \
	$(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(CPPFLAGS) \
	$(AM_CFLAGS) $(CFLAGS)

noinst_HEADERS = lis_matvec_opencl.h lis_opencl_loader.h \
                 lis_opencl_mfamg_view.h lis_opencl_mfamg.h lis_opencl_mfamg_sa.h lis_opencl_mpi.h lis_opencl_multigpu.h \
                 lis_opencl_kernels.h lis_opencl_device.h \
                 lis_opencl_state.h lis_opencl_context.h \
                 lis_opencl_spmv.h lis_opencl_sell.h lis_opencl_vector.h \
                 lis_opencl_krylov_ops.h lis_opencl_ilu.h lis_opencl_partition.h lis_opencl_adaptive.inc \
                 lis_opencl_cg_bicgstab.h lis_opencl_gmres.h \
                 lis_opencl_fp32_backend.h lis_opencl_fp32_bridge.h lis_opencl_fp32.h \
                 lis_opencl_fp32_krylov.h lis_opencl_fp32_precon.h lis_opencl_fp32_mpi.h lis_opencl_fp32_multigpu.h
opencl_api_headers = opencl_headers/CL/cl.h opencl_headers/CL/cl_platform.h \
                     opencl_headers/CL/cl_version.h opencl_headers/CL/cl_function_types.h
if ENABLE_OPENCL
AM_CPPFLAGS = -I$(srcdir)/opencl_headers
# Keep the libtool object current even with --disable-dependency-tracking.
lis_matvec_csr.lo lis_opencl_fp32_backend.lo: $(noinst_HEADERS) $(opencl_api_headers)
endif
EXTRA_DIST = $(opencl_api_headers) opencl_headers/LICENSE
