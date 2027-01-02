LDADD = -L$(top_builddir)/src -llis@LIBSUFFIX@
AM_CPPFLAGS = -I$(top_builddir) -I$(top_srcdir)/include
AM_FFLAGS = -I$(top_builddir) -I$(top_srcdir)/include
# lis.mod
AM_FCFLAGS = -I$(top_builddir)/src/fortran
AM_LDFLAGS = $(AMDEFS)

EXTRA_DIST = test_ilutp_low_memory_experimental.c ../doc/ilutp-low-memory-experimental.md gen_ilutp_fullfill_case.py gen_stokes_saddle.py benchilutp_rhs_100.mtx defs test.sh testmat.mtx testmat2.mtx testmat3.mtx testmat4.mtx testmat0.mtx testvec0.mtx \
             testmatrixgeneration.c testsplitviewreal64.c testsequence.c \
             test_opencl_block_pencil.c test_opencl_isai_ls.c test_opencl_native_precon.c \
             test_opencl_partition.c test_opencl_recycle_precon.c test_opencl_recycle_composite.c test_opencl_adaptive.c

XFAIL_TESTS =
# Keep running convergence-sensitive tests on non-x86_64 architectures to catch
# crashes/UB, while allowing tight 1e-10/1e-12 floating-point tolerance differences.
if !ARCH_X86_64
XFAIL_TESTS += testkrylovrobust$(EXEEXT) testfgcrodr$(EXEEXT)
endif

testdir = ${prefix}/share/examples/lis

test_DATA = testmat.mtx testmat2.mtx testmat3.mtx testmat4.mtx testmat0.mtx testvec0.mtx

test_SCRIPTS = defs test.sh

test_PROGRAMS = testesubspaceretry etest1 etest2 etest3 etest4 etest5 etest5b etest6 etest7 getest1 \
        getest5 getest5b spmvtest1 spmvtest2 spmvtest2b spmvtest3 spmvtest3b \
        spmvtest4 spmvtest5 test1 test2 test2b test3 test3b test3c \
        test4 test5 test6 test7 testuser testuserrow testuserprecon testmatvecblock \
        testcapabilities testvectornrm2mpi testoperatorrowprecon testsolvercapabilities testsolveroptionreplace testfactorcache \
	testompelastic testmatrixgraph testcomponentnullspace testnullspacelift getestuser testoperator getestoperator testdiagonal \
        testpreconlifecycle testhybridnested testjacobiuser testpreconpsd testpreconreuse testeigenbreakdown testrqirestore \
        testrhistoryerror testrepeatedsystems testpreconpolicy testgmreswork \
        testsolvermonitor testsolvercallbackpaths testsolvercallbackcert testworkcompat \
        testworkreuse testprebuiltuser testshellscale testsymmdiagguard testilupivot \
        testparamupdate testbreakretry testchangingsystem testkrylovrobust testnearnullspace \
        testcoarsesetup testcoarseapply testgcrodroptions testgcrodrconfig testgcrodrsequence \
        testmatrixgeneration testexternalstorage testmatrixmaterialize testmatrixmaterializeomp testmatrixpolicysolve testfrozenilut benchfrozenilut testsplitview testsplitviewi64 testsplitviewreal64 testmatrixoperatorlifecycle testmatrixoperatormpi testsequence testwarmstart testrecovery \
        testthreads testfgcrodr testfgcrodrmaxiter testfgcrodrintra testsnapshot testmfamg testmfamggalerkin testexactnullspace testhalfconfig testhalfconvert \
        testfeastfoundation testfeastcontour testfeastshifted testnullspacecandidates testesolverselection \
	testprojectedeigen testprojectedhermitian testblockgram \
	testblockorthogonal testblockrank

# Keep optional session tests separate from the long test_PROGRAMS list.
test_PROGRAMS += testmatrixautosession testvectorreal64 benchautojacobirefresh testabi testgesolvepair testrcoalloc testilutp testilutequil benchilutp benchilutpequil

testabi_SOURCES = testabi.c
testrcoalloc_SOURCES = testrcoalloc.c

testgcrodroptions_SOURCES = testgcrodroptions.c
testfeastfoundation_SOURCES = testfeastfoundation.c
testfeastcontour_SOURCES = testfeastcontour.c
testfeastshifted_SOURCES = testfeastshifted.c
testgcrodrconfig_SOURCES = testgcrodrconfig.c
testgcrodrsequence_SOURCES = testgcrodrsequence.c
testmatrixgeneration_SOURCES = testmatrixgeneration.c
testexternalstorage_SOURCES = testexternalstorage.c
testmatrixmaterialize_SOURCES = testmatrixmaterialize.c
testmatrixmaterializeomp_SOURCES = testmatrixmaterializeomp.c
testmatrixpolicysolve_SOURCES = testmatrixpolicysolve.c
testmatrixautosession_SOURCES = testmatrixautosession.c
benchautojacobirefresh_SOURCES = benchautojacobirefresh.c
testvectorreal64_SOURCES = testvectorreal64.c
testfrozenilut_SOURCES = testfrozenilut.c
testilutp_SOURCES = testilutp.c
testilutequil_SOURCES = testilutequil.c
benchilutpequil_SOURCES = benchilutpequil.c
benchilutp_SOURCES = benchilutp.c
benchfrozenilut_SOURCES = benchfrozenilut.c
testsplitview_SOURCES = testsplitview.c
testsplitviewi64_SOURCES = testsplitviewi64.c
testsplitviewreal64_SOURCES = testsplitviewreal64.c
testmatrixoperatorlifecycle_SOURCES = testmatrixoperatorlifecycle.c
testmatrixoperatormpi_SOURCES = testmatrixoperatormpi.c
testsequence_SOURCES = testsequence.c
testwarmstart_SOURCES = testwarmstart.c
testrecovery_SOURCES = testrecovery.c
if ENABLE_HALF_REAL_DOUBLE
  test_PROGRAMS += testhalfstorage testhalfprobe testhalfdispatch testhalfilukmemory testhalfiluksimd testhalfilut
endif

if ENABLE_FORTRAN
  test_PROGRAMS += etest1f etest4f test1f test4f test7f testfortranargs
endif
if ENABLE_F90
  test_PROGRAMS += test2f test6f test9f
if ENABLE_SAAMG
if ENABLE_MPI
  test_PROGRAMS += test8f
endif
endif
endif

etest1_SOURCES = etest1.c
etest2_SOURCES = etest2.c
etest3_SOURCES = etest3.c
etest4_SOURCES = etest4.c
etest5_SOURCES = etest5.c
etest5b_SOURCES = etest5b.c
etest6_SOURCES = etest6.c
etest7_SOURCES = etest7.c
getest1_SOURCES = getest1.c
getest5_SOURCES = getest5.c
getest5b_SOURCES = getest5b.c
getestoperator_SOURCES = getestoperator.c
spmvtest1_SOURCES = spmvtest1.c
spmvtest2_SOURCES = spmvtest2.c
spmvtest2b_SOURCES = spmvtest2b.c
spmvtest3_SOURCES = spmvtest3.c
spmvtest3b_SOURCES = spmvtest3b.c
spmvtest4_SOURCES = spmvtest4.c
spmvtest5_SOURCES = spmvtest5.c
test1_SOURCES = test1.c
test2_SOURCES = test2.c
test2b_SOURCES = test2b.c
test3_SOURCES = test3.c
test3b_SOURCES = test3b.c
test3c_SOURCES = test3c.c
test4_SOURCES = test4.c
test5_SOURCES = test5.c
test6_SOURCES = test6.c
test7_SOURCES = test7.c
testuser_SOURCES = testuser.c
testuserrow_SOURCES = testuserrow.c
testuserprecon_SOURCES = testuserprecon.c
testmatvecblock_SOURCES = testmatvecblock.c
testcapabilities_SOURCES = testcapabilities.c
testvectornrm2mpi_SOURCES = testvectornrm2mpi.c
testoperatorrowprecon_SOURCES = testoperatorrowprecon.c
testsolvercapabilities_SOURCES = testsolvercapabilities.c
testsolveroptionreplace_SOURCES = testsolveroptionreplace.c
testfactorcache_SOURCES = testfactorcache.c
testompelastic_SOURCES = testompelastic.c
testmatrixgraph_SOURCES = testmatrixgraph.c
testcomponentnullspace_SOURCES = testcomponentnullspace.c
testnullspacelift_SOURCES = testnullspacelift.c
testhalfconfig_SOURCES = testhalfconfig.c
testhalfconvert_SOURCES = testhalfconvert.c
testhalfstorage_SOURCES = testhalfstorage.c
testhalfprobe_SOURCES = testhalfprobe.c
testhalfdispatch_SOURCES = testhalfdispatch.c
testhalfilukmemory_SOURCES = testhalfilukmemory.c
testhalfiluksimd_SOURCES = testhalfiluksimd.c
testhalfilut_SOURCES = testhalfilut.c
testsnapshot_SOURCES = testsnapshot.c
testmfamg_SOURCES = testmfamg.c
testmfamggalerkin_SOURCES = testmfamggalerkin.c
getestuser_SOURCES = getestuser.c
testoperator_SOURCES = testoperator.c
testdiagonal_SOURCES = testdiagonal.c
testpreconlifecycle_SOURCES = testpreconlifecycle.c
testhybridnested_SOURCES = testhybridnested.c
testjacobiuser_SOURCES = testjacobiuser.c
testpreconpsd_SOURCES = testpreconpsd.c
testpreconreuse_SOURCES = testpreconreuse.c
testeigenbreakdown_SOURCES = testeigenbreakdown.c
testesubspaceretry_SOURCES = testesubspaceretry.c
testprojectedeigen_SOURCES = testprojectedeigen.c
testprojectedhermitian_SOURCES = testprojectedhermitian.c
testblockgram_SOURCES = testblockgram.c
testblockorthogonal_SOURCES = testblockorthogonal.c
testblockrank_SOURCES = testblockrank.c
testnullspacecandidates_SOURCES = testnullspacecandidates.c
testesolverselection_SOURCES = testesolverselection.c
testrqirestore_SOURCES = testrqirestore.c
testrepeatedsystems_SOURCES = testrepeatedsystems.c
testpreconpolicy_SOURCES = testpreconpolicy.c
testgmreswork_SOURCES = testgmreswork.c
testsolvermonitor_SOURCES = testsolvermonitor.c
testsolvercallbackpaths_SOURCES = testsolvercallbackpaths.c
testsolvercallbackcert_SOURCES = testsolvercallbackcert.c
testworkcompat_SOURCES = testworkcompat.c
testworkreuse_SOURCES = testworkreuse.c
testprebuiltuser_SOURCES = testprebuiltuser.c
testshellscale_SOURCES = testshellscale.c
testsymmdiagguard_SOURCES = testsymmdiagguard.c
testnearnullspace_SOURCES = testnearnullspace.c
testcoarsesetup_SOURCES = testcoarsesetup.c
testcoarseapply_SOURCES = testcoarseapply.c
testilupivot_SOURCES = testilupivot.c
testparamupdate_SOURCES = testparamupdate.c
testbreakretry_SOURCES = testbreakretry.c
testchangingsystem_SOURCES = testchangingsystem.c
testkrylovrobust_SOURCES = testkrylovrobust.c

if ENABLE_FORTRAN
  etest1f_SOURCES = etest1f.F
  etest4f_SOURCES = etest4f.F
  test1f_SOURCES = test1f.F
  test4f_SOURCES = test4f.F
  testfortranargs_SOURCES = testfortranargs.F
  test7f_SOURCES = test7f.F
endif
if ENABLE_F90
  test2f_SOURCES = test2f.F90
  test6f_SOURCES = test6f.F90
  test9f_SOURCES = test9f.F90
  test8f_SOURCES = test8f.F90
endif

bin_PROGRAMS = esolve esolver gesolve gesolver hpcg_kernel hpcg_spmvtest lsolve spmvtest1 spmvtest2 spmvtest2b spmvtest3 spmvtest3b spmvtest4 spmvtest5

lsolve_SOURCES = test1.c
esolve_SOURCES = etest5.c
esolver_SOURCES = etest5b.c
gesolve_SOURCES = getest5.c
gesolver_SOURCES = getest5b.c
hpcg_kernel_SOURCES = test3b.c
hpcg_spmvtest_SOURCES = spmvtest3b.c

PPF77COMPILE = $(F77) $(AMDEFS) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) \
	$(AM_CPPFLAGS) $(CPPFLAGS) $(AM_FFLAGS) $(FFLAGS)
LTPPF77COMPILE = $(LIBTOOL) --mode=compile --tag=F77 $(F77) $(AMDEFS) $(DEFS) \
	$(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(CPPFLAGS) \
	$(AM_FFLAGS) $(FFLAGS)
COMPILE = $(CC) $(AMDEFS) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) \
	$(CPPFLAGS) $(AM_CFLAGS) $(CFLAGS)
LTCOMPILE = $(LIBTOOL) --mode=compile --tag=CC $(CC) $(AMDEFS) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(CPPFLAGS) \
	$(AM_CFLAGS) $(CFLAGS)

if ENABLE_SAAMG
  LINK = $(LIBTOOL) --mode=link $(FC) \
	$(AM_LDFLAGS) $(LDFLAGS) $(FCLDFLAGS) -o $@ $(LIBS) $(CLIBS)
  F77LINK = $(LIBTOOL) --mode=link $(FC) \
	$(AM_LDFLAGS) $(LDFLAGS) -o $@ $(LIBS) $(CLIBS)
else
if ENABLE_FORTRAN
  LINK = $(LIBTOOL) --mode=link $(FC) \
	$(AM_LDFLAGS) $(LDFLAGS) $(FCLDFLAGS) -o $@ $(LIBS) $(CLIBS)
  F77LINK = $(LIBTOOL) --mode=link $(F77) \
	$(AM_LDFLAGS) $(LDFLAGS) -o $@ $(LIBS) $(CLIBS)
else
  LINK = $(LIBTOOL) --mode=link $(CC) $(AM_LDFLAGS) $(LDFLAGS) -o $@ $(LIBS)
endif
endif

CLEANFILES = *.il *.mod


TESTS_ENVIRONMENT = top_builddir=$(top_builddir) testdir=$(testdir) \
                    enable_f90=$(enable_f90) \
                    enable_fortran=$(enable_fortran) \
                    enable_mpi=$(enable_mpi) \
                    enable_omp=$(enable_omp) \
                    enable_quad=$(enable_quad) \
                    enable_half=$(enable_half) \
                    enable_longdouble=$(enable_longdouble) \
                    enable_complex=$(enable_complex) \
                    enable_saamg=$(enable_saamg) \
                    MPIRUN=$(MPIRUN) MPINP=$(MPINP)

TESTS = testsnapshot$(EXEEXT) test.sh testuserrow$(EXEEXT) testuserprecon$(EXEEXT) testmatvecblock$(EXEEXT) testcapabilities$(EXEEXT) testvectornrm2mpi$(EXEEXT) testoperatorrowprecon$(EXEEXT) testsolvercapabilities$(EXEEXT) \
	testsolveroptionreplace$(EXEEXT) testfactorcache$(EXEEXT) testompelastic$(EXEEXT) \
	testmatrixgraph$(EXEEXT) testcomponentnullspace$(EXEEXT) testnullspacelift$(EXEEXT) \
        testpreconlifecycle$(EXEEXT) testhybridnested$(EXEEXT) testjacobiuser$(EXEEXT) testpreconpsd$(EXEEXT) \
        testpreconreuse$(EXEEXT) testesubspaceretry$(EXEEXT) testprojectedeigen$(EXEEXT) testprojectedhermitian$(EXEEXT) testblockgram$(EXEEXT) testblockorthogonal$(EXEEXT) testblockrank$(EXEEXT) testeigenbreakdown$(EXEEXT) testrqirestore$(EXEEXT) testrhistoryerror$(EXEEXT) \
        testrepeatedsystems$(EXEEXT) testpreconpolicy$(EXEEXT) testgmreswork$(EXEEXT) \
        testsolvermonitor$(EXEEXT) testsolvercallbackpaths$(EXEEXT) \
        testsolvercallbackcert$(EXEEXT) testworkcompat$(EXEEXT) \
        testworkreuse$(EXEEXT) testprebuiltuser$(EXEEXT) testshellscale$(EXEEXT) \
        testsymmdiagguard$(EXEEXT) testilupivot$(EXEEXT) testparamupdate$(EXEEXT) \
        testbreakretry$(EXEEXT) testchangingsystem$(EXEEXT) testkrylovrobust$(EXEEXT) \
        testnearnullspace$(EXEEXT) testcoarsesetup$(EXEEXT) testcoarseapply$(EXEEXT) \
        testgcrodroptions$(EXEEXT) testgcrodrconfig$(EXEEXT) testgcrodrsequence$(EXEEXT) \
        testmatrixgeneration$(EXEEXT) testexternalstorage$(EXEEXT) testmatrixmaterialize$(EXEEXT) testmatrixpolicysolve$(EXEEXT) testfrozenilut$(EXEEXT) testsplitview$(EXEEXT) testsplitviewi64$(EXEEXT) testsplitviewreal64$(EXEEXT) testmatrixoperatorlifecycle$(EXEEXT) testsequence$(EXEEXT) \
        testmatrixgeneration$(EXEEXT) testexternalstorage$(EXEEXT) testmatrixmaterialize$(EXEEXT) testfrozenilut$(EXEEXT) testsplitview$(EXEEXT) testsplitviewi64$(EXEEXT) testmatrixoperatorlifecycle$(EXEEXT) testsequence$(EXEEXT) \
        testwarmstart$(EXEEXT) testrecovery$(EXEEXT) testthreads$(EXEEXT) \
        testfgcrodr$(EXEEXT) testfgcrodrmaxiter$(EXEEXT) testfgcrodrintra$(EXEEXT) testmfamg$(EXEEXT) testmfamggalerkin$(EXEEXT) testexactnullspace$(EXEEXT) \
        testhalfconfig$(EXEEXT) testhalfconvert$(EXEEXT) testnullspacecandidates$(EXEEXT) testesolverselection$(EXEEXT)

# Every storage format against the matrix entries.
test_PROGRAMS += testmatrixformats
testmatrixformats_SOURCES = testmatrixformats.c
TESTS += testmatrixformats$(EXEEXT)

TESTS += testilutp$(EXEEXT) testilutequil$(EXEEXT)

# Explicitly run all new regression binaries under make check.
TESTS += testmatrixautosession$(EXEEXT) testvectorreal64$(EXEEXT) testgesolvepair$(EXEEXT) testabi$(EXEEXT) testrcoalloc$(EXEEXT)

if ENABLE_HALF_REAL_DOUBLE
TESTS += testhalfstorage$(EXEEXT) testhalfprobe$(EXEEXT) testhalfdispatch$(EXEEXT) \
         testhalfilukmemory$(EXEEXT) testhalfiluksimd$(EXEEXT) \
         testhalfilut$(EXEEXT)
endif

installcheck: 
	@if test ! -f $(testdir)/test.sh; then \
	    echo '=== Test programs not installed'; \
	    exit; \
	fi; \
	$(TESTS_ENVIRONMENT) $(testdir)/test.sh


testthreads_SOURCES = testthreads.c
testfgcrodr_SOURCES = testfgcrodr.c
testfgcrodrmaxiter_SOURCES = testfgcrodrmaxiter.c
testfgcrodrintra_SOURCES = testfgcrodrintra.c
test_PROGRAMS += testfgcrodrblocked
testfgcrodrblocked_SOURCES = testfgcrodrblocked.c
TESTS += testfgcrodrblocked$(EXEEXT)

# Independent cross-operator FGCRO-DR TRANSPORT regression (from develop).
test_PROGRAMS += testfgcrodrtransport
testfgcrodrtransport_SOURCES = testfgcrodrtransport.c
TESTS += testfgcrodrtransport$(EXEEXT)

testgesolvepair_SOURCES = testgesolvepair.c

# Native restarted Krylov eigensolver numerical regressions.
test_PROGRAMS += test_krylov_modes test_krylov_sparse test_krylov_regression test_krylov_lis test_krylov_semidefinite test_krylov_stress test_krylov_inertia test_krylov_window test_krylov_openmp test_krylov_projected test_krylov_workspace test_krylov_unified test_krylov_adaptive_ex test_krylov_api_contract test_krylov_residual_reuse test_krylov_both_ends test_krylov_be_lock_order
test_krylov_modes_SOURCES = test_krylov_modes.c
test_krylov_sparse_SOURCES = test_krylov_sparse.c

test_krylov_regression_SOURCES = test_krylov_regression.c
test_krylov_lis_SOURCES = test_krylov_lis.c
test_krylov_semidefinite_SOURCES = test_krylov_semidefinite.c
test_krylov_stress_SOURCES = test_krylov_stress.c
test_krylov_inertia_SOURCES = test_krylov_inertia.c
test_krylov_window_SOURCES = test_krylov_window.c
test_krylov_openmp_SOURCES = test_krylov_openmp.c
test_krylov_projected_SOURCES = test_krylov_projected.c
test_krylov_workspace_SOURCES = test_krylov_workspace.c
test_krylov_unified_SOURCES = test_krylov_unified.c
test_krylov_adaptive_ex_SOURCES = test_krylov_adaptive_ex.c
test_krylov_api_contract_SOURCES = test_krylov_api_contract.c
test_krylov_residual_reuse_SOURCES = test_krylov_residual_reuse.c
test_krylov_both_ends_SOURCES = test_krylov_both_ends.c
# This white-box regression includes the native solver C file once; it
# must not link the native solver object from liblis again.
test_krylov_be_lock_order_SOURCES = test_krylov_be_lock_order.c
test_krylov_be_lock_order_LDADD = -lm
TESTS += test_krylov_modes$(EXEEXT) \
         test_krylov_sparse$(EXEEXT) \
         test_krylov_regression$(EXEEXT) \
         test_krylov_lis$(EXEEXT) \
         test_krylov_semidefinite$(EXEEXT) \
         test_krylov_stress$(EXEEXT) \
         test_krylov_inertia$(EXEEXT) \
         test_krylov_window$(EXEEXT) \
         test_krylov_openmp$(EXEEXT) \
         test_krylov_projected$(EXEEXT) \
         test_krylov_workspace$(EXEEXT) \
         test_krylov_unified$(EXEEXT) \
         test_krylov_adaptive_ex$(EXEEXT) \
         test_krylov_api_contract$(EXEEXT) \
         test_krylov_residual_reuse$(EXEEXT) \
         test_krylov_both_ends$(EXEEXT) \
         test_krylov_be_lock_order$(EXEEXT)

# BSR ILUC smoke test: built and executed by the native make check suite.
test_PROGRAMS += testilucbsrsmoke
testilucbsrsmoke_SOURCES = testilucbsrsmoke.c
TESTS += testilucbsrsmoke$(EXEEXT)


# Opt-in native OOM regressions; build and run against the actual LIS library.
if ENABLE_OOM_TESTS
check_PROGRAMS = testoomalloc testoomilu testoomdiag testoomiluc testoomsnapshot testoomrco testcsrtransposeoom
TESTS += testoomalloc$(EXEEXT) testoomilu$(EXEEXT) testoomdiag$(EXEEXT) testoomiluc$(EXEEXT) testoomsnapshot$(EXEEXT) testoomrco$(EXEEXT) testcsrtransposeoom$(EXEEXT)
testoomalloc_SOURCES = testoomalloc.c
testoomilu_SOURCES = testoomilu.c
testoomdiag_SOURCES = testoomdiag.c
testoomiluc_SOURCES = testoomiluc.c
testoomsnapshot_SOURCES = testoomsnapshot.c
testoomrco_SOURCES = testoomrco.c
testcsrtransposeoom_SOURCES = testcsrtransposeoom.c
check_PROGRAMS += testuserrowoom
TESTS += testuserrowoom$(EXEEXT)
testuserrowoom_SOURCES = testuserrowoom.c
if ENABLE_MPI
check_PROGRAMS += testoommpiscale
TESTS += testoommpiscale$(EXEEXT)
testoommpiscale_SOURCES = testoommpiscale.c
endif
endif

# USER-to-CSR row callback bounds are checked in the native test suite.
test_PROGRAMS += testusercsrbounds
testusercsrbounds_SOURCES = testusercsrbounds.c
TESTS += testusercsrbounds$(EXEEXT)

# Native serial/MPI matrix duplication regression. The dedicated MPI CI
# additionally runs two ranks with nonempty ghost communication tables.
test_PROGRAMS += testusermpiduplicate
testusermpiduplicate_SOURCES = testusermpiduplicate.c
TESTS += testusermpiduplicate$(EXEEXT)

# USER callback failure propagation for this Krylov solver family.
test_PROGRAMS += testuserbicgerrors
testuserbicgerrors_SOURCES = testuserbicgerrors.c
TESTS += testuserbicgerrors$(EXEEXT)

# Native USER callback regression for BiCG/BiCR.
test_PROGRAMS += testuserbicgadjoint
testuserbicgadjoint_SOURCES = testuserbicgadjoint.c
TESTS += testuserbicgadjoint$(EXEEXT)

# Native USER callback regression for BiCGSafe/BiCRSafe.
test_PROGRAMS += testuserbicgsafe
testuserbicgsafe_SOURCES = testuserbicgsafe.c
TESTS += testuserbicgsafe$(EXEEXT)

# Native USER callback regression for MINRES initial and in-loop callbacks.
test_PROGRAMS += testuserminreserrors
testuserminreserrors_SOURCES = testuserminreserrors.c
TESTS += testuserminreserrors$(EXEEXT)

# Generic CG USER callback failures and QUAD preconditioner failures.
test_PROGRAMS += testusercgerrors
testusercgerrors_SOURCES = testusercgerrors.c
TESTS += testusercgerrors$(EXEEXT)

# Standalone projected-residual normalization regression.
test_PROGRAMS += testfgmresprojected
testfgmresprojected_SOURCES = testfgmresprojected.c
testfgmresprojected_LDADD = $(LDADD) -lm
TESTS += testfgmresprojected$(EXEEXT)

# Estimate of the available memory.
test_PROGRAMS += testavailablememory
testavailablememory_SOURCES = testavailablememory.c
testavailablememory_LDADD = $(LDADD) -lm
TESTS += testavailablememory$(EXEEXT)

# Per-solver MFAMG V-cycle smoothing pass regression.
test_PROGRAMS += testmfamgvcycle
testmfamgvcycle_SOURCES = testmfamgvcycle.c
testmfamgvcycle_LDADD = $(LDADD) -lm
TESTS += testmfamgvcycle$(EXEEXT)

# Smoothed-aggregation MFAMG with a Chebyshev smoother.
test_PROGRAMS += testmfamgsmoothed
testmfamgsmoothed_SOURCES = testmfamgsmoothed.c
testmfamgsmoothed_LDADD = $(LDADD) -lm
TESTS += testmfamgsmoothed$(EXEEXT)

# Newton loop with the FEA profile AUTO_V4 and Eisenstat-Walker forcing.
test_PROGRAMS += testfeanewton
testfeanewton_SOURCES = testfeanewton.c
testfeanewton_LDADD = $(LDADD) -lm
TESTS += testfeanewton$(EXEEXT)

# Rigid body modes of several parts and their classification.
test_PROGRAMS += testrigidbody
testrigidbody_SOURCES = testrigidbody.c
testrigidbody_LDADD = $(LDADD) -lm
TESTS += testrigidbody$(EXEEXT)

# KKT preconditioner with smoothed aggregation for the primal block.
test_PROGRAMS += testkkt
testkkt_SOURCES = testkkt.c
testkkt_LDADD = $(LDADD) -lm
TESTS += testkkt$(EXEEXT)

# Split-triangular arrays from a matrix stored by columns.
test_PROGRAMS += testsplitcolumns
testsplitcolumns_SOURCES = testsplitcolumns.c
testsplitcolumns_LDADD = $(LDADD) -lm
TESTS += testsplitcolumns$(EXEEXT)

# Several right-hand sides for one matrix.
test_PROGRAMS += testsequenceblock
testsequenceblock_SOURCES = testsequenceblock.c
testsequenceblock_LDADD = $(LDADD) -lm
TESTS += testsequenceblock$(EXEEXT)

# Restarts from the true residual and acceptance by backward error.
test_PROGRAMS += testsequencerestart
testsequencerestart_SOURCES = testsequencerestart.c
testsequencerestart_LDADD = $(LDADD) -lm
TESTS += testsequencerestart$(EXEEXT)

# Buckling factors and natural frequencies.
test_PROGRAMS += testbuckling
testbuckling_SOURCES = testbuckling.c
testbuckling_LDADD = $(LDADD) -lm
TESTS += testbuckling$(EXEEXT)

# Opt-in first-level multivector MFAMG aggregation regression.
test_PROGRAMS += testmfamgfineagg
testmfamgfineagg_SOURCES = testmfamgfineagg.c
testmfamgfineagg_LDADD = $(LDADD) -lm
TESTS += testmfamgfineagg$(EXEEXT)

# Opt-in serial MFAMG deep sibling aggregate grouping regression.
test_PROGRAMS += testmfamgdeepmerge
testmfamgdeepmerge_SOURCES = testmfamgdeepmerge.c
TESTS += testmfamgdeepmerge$(EXEEXT)


# Serial experimental MFAMG -> ILUTP composition regression.
test_PROGRAMS += testmfamgilutp
testmfamgilutp_SOURCES = testmfamgilutp.c
testmfamgilutp_LDADD = $(LDADD) -lm
TESTS += testmfamgilutp$(EXEEXT)

# Static condensation with smoothed aggregation, and buckling with it.
test_PROGRAMS += testcondensedelasticity
testcondensedelasticity_SOURCES = testcondensedelasticity.c
testcondensedelasticity_LDADD = $(LDADD) -lm
TESTS += testcondensedelasticity$(EXEEXT)

# Threaded ILUT and ILUT-RAS block factorization.
test_PROGRAMS += testilutras
testilutras_SOURCES = testilutras.c
testilutras_LDADD = $(LDADD) -lm
TESTS += testilutras$(EXEEXT)

# Structural tangents by several methods in turn.
test_PROGRAMS += testfeasolve
testfeasolve_SOURCES = testfeasolve.c
testfeasolve_LDADD = $(LDADD) -lm
TESTS += testfeasolve$(EXEEXT)

# Opt-in generic static condensation and contact-aware solver integration.
test_PROGRAMS += testcondense_core testcomposite_core testcondense_lis testcondense_oom
testcondense_core_SOURCES = testcondense_core.c
testcondense_core_LDADD = $(LDADD) -lm
testcondense_oom_SOURCES = testcondense_oom.c
testcondense_oom_LDADD = $(LDADD) -lm
testcomposite_core_SOURCES = testcomposite_core.c
testcomposite_core_LDADD = $(LDADD) -lm
testcondense_lis_SOURCES = testcondense_lis.c
testcondense_lis_LDADD = $(LDADD) -lm
TESTS += testcondense_core$(EXEEXT) testcomposite_core$(EXEEXT) testcondense_lis$(EXEEXT) testcondense_oom$(EXEEXT)
TESTS += testca_mfamg_ilutp.sh testca_mfamg_profiles.sh testcondense_differential.sh
EXTRA_DIST += testca_mfamg_ilutp.sh testca_mfamg_profiles.sh testcondense_differential.sh

test_PROGRAMS += testuserbicgstabl
testuserbicgstabl_SOURCES = testuserbicgstabl.c
testuserbicgstabl_LDADD = $(LDADD) -lm
TESTS += testuserbicgstabl$(EXEEXT)

test_PROGRAMS += testusercrcomplex
testusercrcomplex_SOURCES = testusercrcomplex.c
testusercrcomplex_LDADD = $(LDADD) -lm
TESTS += testusercrcomplex$(EXEEXT)

test_PROGRAMS += testusercrserrors
testusercrserrors_SOURCES = testusercrserrors.c
testusercrserrors_LDADD = $(LDADD) -lm
TESTS += testusercrserrors$(EXEEXT)

test_PROGRAMS += testuserfgcrodrerrors
testuserfgcrodrerrors_SOURCES = testuserfgcrodrerrors.c
testuserfgcrodrerrors_LDADD = $(LDADD) -lm
TESTS += testuserfgcrodrerrors$(EXEEXT)

test_PROGRAMS += testusergcrodrerrors
testusergcrodrerrors_SOURCES = testusergcrodrerrors.c
testusergcrodrerrors_LDADD = $(LDADD) -lm
TESTS += testusergcrodrerrors$(EXEEXT)

test_PROGRAMS += testusergmreserrors
testusergmreserrors_SOURCES = testusergmreserrors.c
testusergmreserrors_LDADD = $(LDADD) -lm
TESTS += testusergmreserrors$(EXEEXT)

test_PROGRAMS += testusergpbic
testusergpbic_SOURCES = testusergpbic.c
testusergpbic_LDADD = $(LDADD) -lm
TESTS += testusergpbic$(EXEEXT)

test_PROGRAMS += testuseridrcallback
testuseridrcallback_SOURCES = testuseridrcallback.c
testuseridrcallback_LDADD = $(LDADD) -lm
TESTS += testuseridrcallback$(EXEEXT)

test_PROGRAMS += testuserorthominerrors
testuserorthominerrors_SOURCES = testuserorthominerrors.c
testuserorthominerrors_LDADD = $(LDADD) -lm
TESTS += testuserorthominerrors$(EXEEXT)

test_PROGRAMS += testusertfqmrcallback
testusertfqmrcallback_SOURCES = testusertfqmrcallback.c
testusertfqmrcallback_LDADD = $(LDADD) -lm
TESTS += testusertfqmrcallback$(EXEEXT)

test_PROGRAMS += testusereigencgcr
testusereigencgcr_SOURCES = testusereigencgcr.c
testusereigencgcr_LDADD = $(LDADD) -lm
TESTS += testusereigencgcr$(EXEEXT)

test_PROGRAMS += testusereigeninverse
testusereigeninverse_SOURCES = testusereigeninverse.c
testusereigeninverse_LDADD = $(LDADD) -lm
TESTS += testusereigeninverse$(EXEEXT)

test_PROGRAMS += testusereigenpower
testusereigenpower_SOURCES = testusereigenpower.c
testusereigenpower_LDADD = $(LDADD) -lm
TESTS += testusereigenpower$(EXEEXT)

test_PROGRAMS += testusereigenprojection
testusereigenprojection_SOURCES = testusereigenprojection.c
testusereigenprojection_LDADD = $(LDADD) -lm
TESTS += testusereigenprojection$(EXEEXT)

test_PROGRAMS += testusereigenrqiguard
testusereigenrqiguard_SOURCES = testusereigenrqiguard.c
testusereigenrqiguard_LDADD = $(LDADD) -lm
TESTS += testusereigenrqiguard$(EXEEXT)

test_PROGRAMS += testusereigenstatus
testusereigenstatus_SOURCES = testusereigenstatus.c
testusereigenstatus_LDADD = $(LDADD) -lm
TESTS += testusereigenstatus$(EXEEXT)

test_PROGRAMS += testusercomplexadjoint
testusercomplexadjoint_SOURCES = testusercomplexadjoint.c
testusercomplexadjoint_LDADD = $(LDADD) -lm
TESTS += testusercomplexadjoint$(EXEEXT)

test_PROGRAMS += testuserserialcontract
testuserserialcontract_SOURCES = testuserserialcontract.c
testuserserialcontract_LDADD = $(LDADD) -lm
TESTS += testuserserialcontract$(EXEEXT)

# BiCGSTAB(l) initial-iterate regression.
test_PROGRAMS += testbicgstablinit
testbicgstablinit_SOURCES = testbicgstablinit.c
testbicgstablinit_LDADD = $(LDADD) -lm
TESTS += testbicgstablinit$(EXEEXT)

# Adaptive CSR sequence driver.
test_PROGRAMS += testadaptive
testadaptive_SOURCES = testadaptive.c
testadaptive_LDADD = $(LDADD) -lm
TESTS += testadaptive$(EXEEXT)

# GMRES with an ILUTP factor of limited size.
test_PROGRAMS += testboundedilutp
testboundedilutp_SOURCES = testboundedilutp.c
testboundedilutp_LDADD = $(LDADD) -lm
TESTS += testboundedilutp$(EXEEXT)


# Native focused regressions (pcg-kkt); part of make check, not installed.
check-local: check-fea-pcg-kkt
.PHONY: check-fea-pcg-kkt test_block_pcg$(EXEEXT) test_kkt_dense$(EXEEXT)
EXTRA_DIST += ../examples/fea_quickstart/test_block_pcg.c ../examples/fea_quickstart/test_kkt_dense.c ../examples/fea_quickstart/fea_dof_scale.h
CLEANFILES += test_block_pcg$(EXEEXT) test_kkt_dense$(EXEEXT) test_block_pcg.$(OBJEXT) test_kkt_dense.$(OBJEXT)
check-fea-pcg-kkt: test_block_pcg$(EXEEXT) test_kkt_dense$(EXEEXT)
	@set -e; for t in test_block_pcg$(EXEEXT) test_kkt_dense$(EXEEXT); do \
	  rc=0; ./$$t || rc=$$?; \
	  case $$rc in 0) echo "PASS: $$t";; 77) echo "SKIP: $$t";; *) echo "FAIL: $$t ($$rc)"; exit 1;; esac; \
	done
test_block_pcg$(EXEEXT):
	$(COMPILE) -c $(srcdir)/../examples/fea_quickstart/test_block_pcg.c -o test_block_pcg.$(OBJEXT)
	$(LINK) test_block_pcg.$(OBJEXT) $(LDADD) $(LIBS)
test_kkt_dense$(EXEEXT):
	$(COMPILE) -c $(srcdir)/../examples/fea_quickstart/test_kkt_dense.c -o test_kkt_dense.$(OBJEXT)
	$(LINK) test_kkt_dense.$(OBJEXT) $(LDADD) $(LIBS)

# Native focused regressions (ilutp); part of make check, not installed.
check-local: check-fea-ilutp
.PHONY: check-fea-ilutp test_ilutp_tri_levels$(EXEEXT)
EXTRA_DIST += ../examples/fea_quickstart/test_ilutp_tri_levels.c
CLEANFILES += test_ilutp_tri_levels$(EXEEXT) test_ilutp_tri_levels.$(OBJEXT)
check-fea-ilutp: test_ilutp_tri_levels$(EXEEXT)
	@set -e; for t in test_ilutp_tri_levels$(EXEEXT); do \
	  rc=0; ./$$t || rc=$$?; \
	  case $$rc in 0) echo "PASS: $$t";; 77) echo "SKIP: $$t";; *) echo "FAIL: $$t ($$rc)"; exit 1;; esac; \
	done
test_ilutp_tri_levels$(EXEEXT):
	$(COMPILE) -c $(srcdir)/../examples/fea_quickstart/test_ilutp_tri_levels.c -o test_ilutp_tri_levels.$(OBJEXT)
	$(LINK) test_ilutp_tri_levels.$(OBJEXT) $(LDADD) $(LIBS)

CLEANFILES += test_ilutp_low_memory_experimental$(EXEEXT) test_ilutp_low_memory_experimental.$(OBJEXT)
# Bounded ILUTP and lazy Krylov regression; 77 means unsupported build.
check-local: check-ilutp-low-memory
.PHONY: check-ilutp-low-memory test_ilutp_low_memory_experimental$(EXEEXT)
check-ilutp-low-memory: test_ilutp_low_memory_experimental$(EXEEXT)
	@set -e; t=test_ilutp_low_memory_experimental$(EXEEXT); \
	  rc=0; OMP_NUM_THREADS=1 ./$$t || rc=$$?; \
	  case $$rc in 0) echo "PASS: $$t";; 77) echo "SKIP: $$t";; *) echo "FAIL: $$t ($$rc)"; exit 1;; esac
test_ilutp_low_memory_experimental$(EXEEXT):
	$(COMPILE) -c $(srcdir)/test_ilutp_low_memory_experimental.c -o test_ilutp_low_memory_experimental.$(OBJEXT)
	$(LINK) test_ilutp_low_memory_experimental.$(OBJEXT) $(LDADD) $(LIBS)

CLEANFILES += testompblocks$(EXEEXT) testompblocks.$(OBJEXT)
# Focused OpenMP reproducibility regression (issue #330).
check-local: check-omp-fixed-blocks
.PHONY: check-omp-fixed-blocks testompblocks$(EXEEXT)
OMP_FIXED_TEST_SIDE = 40
OMP_FIXED_TEST_BLOCK = 127
OMP_FIXED_TEST_REQUIRED = 0
check-omp-fixed-blocks:
	@set -e; \
	  skip () { echo "SKIP: fixed blocks $$1"; if test "$(OMP_FIXED_TEST_REQUIRED)" = 1; then exit 1; fi; exit 0; }; \
	  if test "$(enable_mpi)" = yes || test "$(enable_complex)" = yes || test "$(enable_longdouble)" = yes; then \
	    skip "require native real double non-MPI LIS"; \
	  fi; \
	  for tool in bash realpath mktemp cmp; do \
	    if ! command -v $$tool >/dev/null 2>&1; then skip "require $$tool"; fi; \
	  done; \
	  $(MAKE) $(AM_MAKEFLAGS) testompblocks$(EXEEXT); \
	  out=$$(mktemp -d); trap 'rm -rf "$$out"' 0; \
	  mode=serial; if test "$(enable_omp)" = yes; then mode=openmp; fi; \
	  bash "$(srcdir)/testompblocks.sh" "./testompblocks$(EXEEXT)" "$$out" "$$mode" "$(OMP_FIXED_TEST_SIDE)" "$(OMP_FIXED_TEST_BLOCK)"
testompblocks$(EXEEXT):
	$(COMPILE) -c $(srcdir)/testompblocks.c -o testompblocks.$(OBJEXT)
	$(LINK) testompblocks.$(OBJEXT) $(LDADD) $(LIBS)

# Opt-in GPU correctness and matrix-residency regression; 77 means SKIP.
if ENABLE_OPENCL
  test_PROGRAMS += test_opencl_csr
  test_opencl_csr_SOURCES = test_opencl_csr.c
  test_opencl_csr_CPPFLAGS = $(AM_CPPFLAGS) -I$(top_srcdir)/src/matvec/opencl_headers
  test_opencl_csr_LDADD =
  TESTS += test_opencl_csr$(EXEEXT)
  test_PROGRAMS += test_opencl_cg bench_opencl_native
  bench_opencl_native_SOURCES = bench_opencl_native.c
  test_opencl_cg_SOURCES = test_opencl_cg.c
  TESTS += test_opencl_cg$(EXEEXT)
  test_PROGRAMS += test_opencl_fp32
  test_opencl_fp32_SOURCES = test_opencl_fp32.c
  test_opencl_fp32_CPPFLAGS = $(AM_CPPFLAGS) -I$(top_srcdir)/src/matvec/opencl_headers
  test_opencl_fp32_LDADD =
  TESTS += test_opencl_fp32$(EXEEXT)
if ENABLE_MPI
  test_PROGRAMS += test_opencl_mpi
  test_opencl_mpi_SOURCES = test_opencl_mpi.c
  test_PROGRAMS += test_opencl_fp32_mpi
  test_opencl_fp32_mpi_SOURCES = test_opencl_fp32_mpi.c
else
  test_PROGRAMS += test_opencl_fp32_krylov_native test_opencl_fp32_precon_native
  test_opencl_fp32_krylov_native_SOURCES = test_opencl_fp32_krylov_native.c
  test_opencl_fp32_precon_native_SOURCES = test_opencl_fp32_precon_native.c
endif
endif

