noinst_LTLIBRARIES = libfortran.la
libfortran_la_SOURCES = lisf_array.c \
lisf_esolver.c \
lisf_init.F \
lisf_matrix.c \
lisf_matvec.c \
lisf_precon.c \
lisf_solver.c \
lisf_system.c \
lisf_vector.c

EXTRA_DIST = lis_module.F90.in gen_lis_module.py

# Module "lis" (lis_module.F90 is generated, see gen_lis_module.py)
if ENABLE_F90
  libfortran_la_SOURCES += lis_module.F90
endif


AM_CPPFLAGS = -I$(top_srcdir)/include
CLEANFILES = *.il *.mod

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
PPFCCOMPILE = $(FC) $(AMDEFS) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) \
	$(AM_CPPFLAGS) $(CPPFLAGS) $(AM_FCFLAGS) $(FCFLAGS)
LTPPFCCOMPILE = $(LIBTOOL) --mode=compile $(FC) $(AMDEFS) $(DEFS) \
	$(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(CPPFLAGS) \
	$(AM_FCFLAGS) $(FCFLAGS)

if ENABLE_F90
install-data-local:
	$(MKDIR_P) "$(DESTDIR)$(includedir)"
	$(INSTALL_DATA) lis.mod "$(DESTDIR)$(includedir)/lis.mod"

uninstall-local:
	rm -f "$(DESTDIR)$(includedir)/lis.mod"
endif
