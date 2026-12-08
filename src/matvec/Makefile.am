noinst_LTLIBRARIES = libmatvec.la
libmatvec_la_SOURCES = lis_matvec.c \
lis_matvec_bsc.c \
lis_matvec_bsr.c \
lis_matvec_csc.c \
lis_matvec_coo.c \
lis_matvec_csr.c \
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

# Private OpenCL declarations and runtime discovery; no compiled LIS objects.
EXTRA_DIST = lis_opencl_loader.h lis_opencl_device.h \
             opencl_headers/CL/cl.h opencl_headers/CL/cl_platform.h \
             opencl_headers/CL/cl_version.h opencl_headers/CL/cl_function_types.h \
             opencl_headers/LICENSE

EXTRA_DIST += lis_matvec_opencl.h
if ENABLE_OPENCL
AM_CPPFLAGS = -I$(srcdir)/opencl_headers
lis_matvec_csr.lo: $(EXTRA_DIST)
endif
