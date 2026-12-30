noinst_LTLIBRARIES = libprecon.la
libprecon_la_SOURCES = lis_precon.c \
lis_precon_operator_row.c \
lis_precon_ads.c \
lis_precon_hybrid.c \
lis_precon_iluc.c \
lis_precon_iluk.c \
lis_precon_ilut.c \
lis_precon_ilut_ras.c \
lis_precon_ilutblk.c \
lis_precon_is.c \
lis_precon_jacobi.c \
lis_precon_mfamg.c \
lis_precon_mfamg_ilutp.c \
lis_camfamg_composite_core.c \
lis_precon_saamg.c \
lis_precon_sainv.c \
lis_precon_ssor.c  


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

# Included by lis_precon_mfamg.c; distribute with release archives.
EXTRA_DIST = lis_csr_validate_real64.h lis_mfamg_spai.inc lis_mfamg_sa.h lis_mfamg_sa.inc lis_mfamg_sa_cycle.inc lis_mfamg_sa_block.inc lis_mfamg_star_schur.inc lis_precon_ilutp.inc lis_ilutp_bounded_parallel.inc lis_ilut_min_degree.inc lis_ilut_nested_dissection.inc lis_ilut_order_select.inc lis_ilutp_refactor.inc lis_precon_kkt.inc lis_ilut_ras_export.h

