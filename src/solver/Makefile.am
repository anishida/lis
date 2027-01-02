noinst_LTLIBRARIES = libsolver.la
libsolver_la_SOURCES = lis_solver.c lis_solver_nearnullspace.c \
lis_solver_nullspace_candidates.c lis_solver_component_nullspace.c lis_solver_rigid_body.c \
lis_solver_nullspace_lift.c lis_solver_nullspace_query.c \
lis_solver_capabilities.c lis_solver_options.c lis_factor_cache.c lis_solve_bounded_ilutp.c lis_adaptive.c \
lis_solver_bicg.c \
lis_solver_bicgsafe.c \
lis_solver_bicgstab.c \
lis_solver_bicgstabl.c \
lis_solver_cg.c \
lis_solver_cgs.c \
lis_solver_gmres.c \
lis_solver_gcrodr.c \
lis_solver_fgcrodr.c \
lis_solver_gpbicg.c \
lis_solver_gs.c \
lis_solver_idrs.c \
lis_solver_jacobi.c \
lis_solver_minres.c \
lis_solver_orthomin.c \
lis_solver_qmr.c \
lis_solver_sor.c      


EXTRA_DIST = lis_solve_sequence_block.inc lis_solve_block_kernel.inc lis_solve_modes.inc lis_solve_modes_kernel.inc

AM_CFLAGS = -I$(top_srcdir)/include
CLEANFILES = *.il

PPF77COMPILE = $(F77) $(AMDEFS) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) \
	$(AM_CPPFLAGS) $(CPPFLAGS) $(AM_FFLAGS) $(FFLAGS)
LTPPF77COMPILE = $(LIBTOOL) --mode=compile --tag=F77 $(F77) $(AMDEFS) $(DEFS) \
	$(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(CPPFLAGS) \
	$(AM_FFLAGS) $(FFLAGS)
COMPILE = $(CC) $(AMDEFS) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) \
	$(CPPFLAGS) $(AM_CFLAGS) $(CFLAGS)
LTCOMPILE = $(LIBTOOL) --mode=compile --tag=CC $(CC) $(AMDEFS) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(CPPFLAGS) \
	$(AM_CFLAGS) $(CFLAGS)
