C   Copyright (C) 2005 The Scalable Software Infrastructure Project. 
C   All rights reserved.
C
C   Redistribution and use in source and binary forms, with or without
C   modification, are permitted provided that the following conditions
C   are met:
C   1. Redistributions of source code must retain the above copyright
C      notice, this list of conditions and the following disclaimer.
C   2. Redistributions in binary form must reproduce the above
C      copyright notice, this list of conditions and the following
C      disclaimer in the documentation and/or other materials provided
C      with the distribution.
C   3. Neither the name of the project nor the names of its
C      contributors may be used to endorse or promote products derived
C      from this software without specific prior written permission.
C
C   THIS SOFTWARE IS PROVIDED BY THE SCALABLE SOFTWARE INFRASTRUCTURE
C   PROJECT ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING,
C   BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND
C   FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL
C   THE SCALABLE SOFTWARE INFRASTRUCTURE PROJECT BE LIABLE FOR ANY
C   DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
C   DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
C   GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
C   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
C   WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
C   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
C   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

      implicit none
      
#include "lisf.h"

      LIS_COMPLEX z,dot
      LIS_VECTOR v
      LIS_INTEGER n,ln,comm,ierr
      LIS_REAL nrm2

      n = 10
      ln = 0

      call lis_initialize(ierr)

      comm = LIS_COMM_WORLD      

      z = (1.0, 2.0);
      write(*,'(a,a,f0.6,a,f0.6,a)') 'complex number z = ',
     .     '(',real(z),', ',imag(z),')'

#ifdef COMPLEX      
      call lis_vector_create(comm,v,ierr)
      call lis_vector_set_size(v,ln,n,ierr)
      call lis_vector_set_all(z,v,ierr)
      write(*,'(a)') 'complex vector v = '
      call lis_vector_print(v,ierr)
      call lis_vector_conjugate(v,ierr)
      write(*,'(a)') 'conj(v) = '      
      call lis_vector_print(v,ierr)      
      call lis_vector_dot(v,v,dot,ierr)      
      call lis_vector_nrm2(v,nrm2,ierr)
      write(*,'(a,a,f0.6,a,f0.6,a)') 'inner product (v,v) = ',
     .     '(',real(dot),', ',imag(dot),')'
      write(*,'(a,f0.6)') '2-norm of v = ', nrm2
      write(*,'(a,f0.6)') 'abs(z) = ', abs(z)      
      call lis_vector_destroy(v,ierr)
#endif      

#if !defined(USE_MPI) && !defined(COMPLEX) && !defined(LONG__DOUBLE)
      call test_native_precon_f(comm)
      call test_sequence_refresh_f(comm)
      call test_native_block_f(comm)
      call test_lobpcg_f(comm)
      call test_singularity_f(comm)
#endif
      call lis_finalize(ierr)

      stop
      end

#if !defined(USE_MPI) && !defined(COMPLEX) && !defined(LONG__DOUBLE)
C     Exercise the actual Fortran entry points on manufactured systems.
      subroutine test_native_precon_f(comm)
      implicit none
      LIS_INTEGER comm,ierr,i,n,age,step,mode,ptype
      LIS_MATRIX a
      LIS_VECTOR b,x,u,r,z(1)
      LIS_SOLVER solver
      
      if (LIS_PRECON_TYPE_KKT .ne. 14 .or.
     .    LIS_PRECON_TYPE_USERDEF .ne. 15) stop 1

C     KKT with a regularized multiplier block and nonzero coupling.
      n=6
      call lis_matrix_create(comm,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_size(a,0,n,ierr)
      call check_native_precon_f(ierr)
      do i=1,n
         if(i.le.4)then
            call lis_matrix_set_value(LIS_INS_VALUE,i,i,
     .           4.0d0,a,ierr)
         else
            call lis_matrix_set_value(LIS_INS_VALUE,i,i,
     .           -3.0d0,a,ierr)
         endif
         call check_native_precon_f(ierr)
      enddo
      call lis_matrix_set_value(LIS_INS_VALUE,1,5,1.0d0,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_value(LIS_INS_VALUE,5,1,1.0d0,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_type(a,LIS_MATRIX_CSR,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_assemble(a,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,b,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,x,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,u,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,r,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_set_all(1.0d0,u,ierr)
      call check_native_precon_f(ierr)
      call lis_matvec(a,u,b,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_create(solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_option(
     .     '-i fgmres -p kkt -kkt_primal 4 -scale none',
     .     solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_option('-tol 1e-10 -maxiter 100',
     .     solver,ierr)
      call check_native_precon_f(ierr)
      do mode=0,1
         if(mode.eq.0)then
            call lis_solver_set_option('-kkt_triangular 0',
     .           solver,ierr)
         else
            call lis_solver_set_option('-kkt_triangular 1',
     .           solver,ierr)
         endif
         call check_native_precon_f(ierr)
         call lis_vector_set_all(0.0d0,x,ierr)
         call check_native_precon_f(ierr)
         call lis_solve(a,b,x,solver,ierr)
         call check_native_precon_f(ierr)
         call lis_solver_get_precon(solver,ptype,ierr)
         call check_native_precon_f(ierr)
         if(ptype.ne.LIS_PRECON_TYPE_KKT) stop 1
         call certify_native_precon_f(a,b,x,r,solver)
      enddo
      call lis_solver_destroy(solver,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(r,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(u,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(x,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(b,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_destroy(a,ierr)
      call check_native_precon_f(ierr)
      write(*,*) 'FORTRAN KKT PASS'

C     SPD chain for balanced correction and adaptive MFAMG.
      n=32
      call lis_matrix_create(comm,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_size(a,0,n,ierr)
      call check_native_precon_f(ierr)
      do i=1,n
         call lis_matrix_set_value(LIS_INS_VALUE,i,i,
     .        2.0d0,a,ierr)
         call check_native_precon_f(ierr)
         if(i.gt.1)then
            call lis_matrix_set_value(LIS_INS_VALUE,i,i-1,
     .           -1.0d0,a,ierr)
            call check_native_precon_f(ierr)
         endif
         if(i.lt.n)then
            call lis_matrix_set_value(LIS_INS_VALUE,i,i+1,
     .           -1.0d0,a,ierr)
            call check_native_precon_f(ierr)
         endif
      enddo
      call lis_matrix_set_type(a,LIS_MATRIX_CSR,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_assemble(a,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,b,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,x,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,u,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,r,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,z(1),ierr)
      call check_native_precon_f(ierr)
      call lis_vector_set_all(1.0d0,z(1),ierr)
      call check_native_precon_f(ierr)
      call lis_vector_set_all(1.0d0,u,ierr)
      call check_native_precon_f(ierr)
      call lis_matvec(a,u,b,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_create(solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_option(
     .     '-i fgmres -p ilut -ilutp 2 -scale none',
     .     solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_option(
     .     '-omp_num_threads 1 -tol 1e-10 -maxiter 150',
     .     solver,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_set_all(0.0d0,x,ierr)
      call check_native_precon_f(ierr)
      call lis_solve(a,b,x,solver,ierr)
      call check_native_precon_f(ierr)
      call certify_native_precon_f(a,b,x,r,solver)
      call lis_solver_destroy(solver,ierr)
      call check_native_precon_f(ierr)
      write(*,*) 'FORTRAN ILUTP FP32 PASS'

      call lis_solver_create(solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_option('-i cg -p jacobi -scale none',
     .     solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_option('-tol 1e-10 -maxiter 150',
     .     solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_near_nullspace(solver,1,z,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_near_nullspace_balanced(
     .     solver,2,ierr)
      if(ierr.ne.1) stop 1
      call lis_solver_set_near_nullspace_balanced(
     .     solver,LIS_TRUE,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_set_all(0.0d0,x,ierr)
      call check_native_precon_f(ierr)
      call lis_solve(a,b,x,solver,ierr)
      call check_native_precon_f(ierr)
      call certify_native_precon_f(a,b,x,r,solver)
      call lis_solver_set_near_nullspace_balanced(
     .     solver,LIS_FALSE,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_near_nullspace(solver,0,z,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_destroy(solver,ierr)
      call check_native_precon_f(ierr)
      write(*,*) 'FORTRAN BALANCED PASS'

      call lis_solver_create(solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_option(
     .     '-i fgmres -p mfamg -scale none',solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_option(
     .     '-tol 1e-10 -maxiter 150 -restart 30',solver,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_amg_coarse_basis(solver,1,z,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_sequence_policy(
     .     solver,LIS_SEQUENCE_POLICY_AUTO,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_sequence_mfamg_adaptive(
     .     solver,0,1,ierr)
      if(ierr.ne.1) stop 1
      call lis_solver_set_sequence_mfamg_adaptive(
     .     solver,2,150,ierr)
      call check_native_precon_f(ierr)
      do step=0,3
         if(step.gt.0)then
            do i=1,n
               call lis_matrix_psd_set_value(LIS_ADD_VALUE,
     .              i,i,0.03d0,a,ierr)
               call check_native_precon_f(ierr)
            enddo
            call lis_matrix_mark_values_changed(a,ierr)
            call check_native_precon_f(ierr)
         endif
         do i=1,n
            call lis_vector_set_value(LIS_INS_VALUE,i,
     .           1.0d0+sin(0.13d0*i+step),u,ierr)
            call check_native_precon_f(ierr)
         enddo
         call lis_matvec(a,u,b,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_set_all(0.0d0,x,ierr)
         call check_native_precon_f(ierr)
         call lis_solve_sequence(a,b,x,solver,ierr)
         call check_native_precon_f(ierr)
         call certify_native_precon_f(a,b,x,r,solver)
         call lis_solver_get_sequence_precon_age(
     .        solver,age,ierr)
         call check_native_precon_f(ierr)
         if(age.ne.mod(step,3)) stop 1
      enddo
      call lis_solver_set_sequence_mfamg_adaptive(
     .     solver,0,0,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_set_amg_coarse_basis(solver,0,z,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_destroy(solver,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(z(1),ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(r,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(u,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(x,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(b,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_destroy(a,ierr)
      call check_native_precon_f(ierr)
      write(*,*) 'FORTRAN ADAPTIVE MFAMG PASS'
      end

C     Check the generated constants and real Fortran calls in both
C     integer widths. Adaptive ILUTP solves are int32-only in C.
      subroutine test_sequence_refresh_f(comm)
      implicit none
      LIS_INTEGER comm,ierr,n,i,policy,got,age,step
C     lisf.h does not currently export the C error-code constants.
      LIS_INTEGER ERR_ILL_ARG
      parameter (ERR_ILL_ARG=1)
      LIS_MATRIX a
      LIS_VECTOR b,x,u,r
      LIS_SOLVER s
      call lis_solver_create(s,ierr)
      call check_native_precon_f(ierr)
      if(LIS_SEQUENCE_PRECON_REFRESH_SAFE.ne.0.or.
     .   LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN.ne.1.or.
     .   LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC.ne.2.or.
     .   LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP.ne.3.or.
     .   LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK.ne.4) stop 1
      call lis_solver_get_sequence_precon_refresh_policy(
     .     s,got,ierr)
      call check_native_precon_f(ierr)
      if(got.ne.LIS_SEQUENCE_PRECON_REFRESH_SAFE) stop 1
      call lis_solver_get_sequence_precon_max_age(s,got,ierr)
      call check_native_precon_f(ierr)
      if(got.ne.0) stop 1
      do policy=0,LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK
         call lis_solver_set_sequence_precon_refresh_policy(
     .        s,policy,ierr)
         call check_native_precon_f(ierr)
         call lis_solver_get_sequence_precon_refresh_policy(
     .        s,got,ierr)
         call check_native_precon_f(ierr)
         if(got.ne.policy) stop 1
      enddo
      policy=-1
      call lis_solver_set_sequence_precon_refresh_policy(
     .     s,policy,ierr)
      if(ierr.ne.ERR_ILL_ARG) stop 1
      call lis_solver_get_sequence_precon_refresh_policy(
     .     s,got,ierr)
      call check_native_precon_f(ierr)
      if(got.ne.LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK) stop 1
C     Select adaptive ILUTP for the age and solve checks below.
      policy=LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP
      call lis_solver_set_sequence_precon_refresh_policy(
     .     s,policy,ierr)
      call check_native_precon_f(ierr)
      age=1
      call lis_solver_set_sequence_precon_max_age(s,age,ierr)
      call check_native_precon_f(ierr)
      call lis_solver_get_sequence_precon_max_age(s,got,ierr)
      call check_native_precon_f(ierr)
      if(got.ne.age) stop 1
      age=-1
      call lis_solver_set_sequence_precon_max_age(s,age,ierr)
      if(ierr.ne.ERR_ILL_ARG) stop 1
      call lis_solver_get_sequence_precon_max_age(s,got,ierr)
      call check_native_precon_f(ierr)
      if(got.ne.1) stop 1
      if(bit_size(got).eq.32)then
         n=4
         call lis_matrix_create(comm,a,ierr)
         call check_native_precon_f(ierr)
         call lis_matrix_set_size(a,0,n,ierr)
         call check_native_precon_f(ierr)
         do i=1,n
            call lis_matrix_set_value(LIS_INS_VALUE,i,i,
     .           4.0d0+i,a,ierr)
            call check_native_precon_f(ierr)
         enddo
         call lis_matrix_set_type(a,LIS_MATRIX_CSR,ierr)
         call check_native_precon_f(ierr)
         call lis_matrix_assemble(a,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_duplicate(a,b,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_duplicate(a,x,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_duplicate(a,u,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_duplicate(a,r,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_set_all(1.0d0,u,ierr)
         call check_native_precon_f(ierr)
         call lis_solver_set_option(
     .        '-i fgmres -p ilut -scale none',s,ierr)
         call check_native_precon_f(ierr)
         call lis_solver_set_option(
     .        '-ilutp 1 -ilutp_full 1 -ilutp_threshold 0',s,ierr)
         call check_native_precon_f(ierr)
         call lis_solver_set_option(
     .        '-ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1',
     .        s,ierr)
         call check_native_precon_f(ierr)
         call lis_solver_set_option(
     .        '-tol 1e-12 -maxiter 40 -restart 10',s,ierr)
         call check_native_precon_f(ierr)
         call lis_solver_set_sequence_policy(
     .        s,LIS_SEQUENCE_POLICY_AUTO,ierr)
         call check_native_precon_f(ierr)
         do step=0,2
            if(step.gt.0)then
               do i=1,n
                  call lis_matrix_psd_set_value(LIS_ADD_VALUE,
     .                 i,i,0.125d0,a,ierr)
                  call check_native_precon_f(ierr)
               enddo
               call lis_matrix_mark_values_changed(a,ierr)
               call check_native_precon_f(ierr)
            endif
            call lis_matvec(a,u,b,ierr)
            call check_native_precon_f(ierr)
            call lis_vector_set_all(0.0d0,x,ierr)
            call check_native_precon_f(ierr)
            call lis_solve_sequence(a,b,x,s,ierr)
            call check_native_precon_f(ierr)
            call certify_native_precon_f(a,b,x,r,s)
            call lis_solver_get_sequence_precon_age(s,age,ierr)
            call check_native_precon_f(ierr)
            if(age.ne.mod(step,2)) stop 1
C           Reapplying the same limit must preserve the current age.
            call lis_solver_set_sequence_precon_max_age(s,1,ierr)
            call check_native_precon_f(ierr)
            call lis_solver_get_sequence_precon_age(s,got,ierr)
            call check_native_precon_f(ierr)
            if(got.ne.age) stop 1
         enddo
         call lis_solver_destroy(s,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_destroy(r,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_destroy(u,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_destroy(x,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_destroy(b,ierr)
         call check_native_precon_f(ierr)
         call lis_matrix_destroy(a,ierr)
         call check_native_precon_f(ierr)
      else
         call lis_solver_destroy(s,ierr)
         call check_native_precon_f(ierr)
      endif
      write(*,*) 'FORTRAN SEQUENCE REFRESH PASS'
      end

      subroutine certify_native_precon_f(a,b,x,r,solver)
      implicit none
      LIS_MATRIX a
      LIS_VECTOR b,x,r
      LIS_SOLVER solver
      LIS_INTEGER ierr,status
      LIS_REAL rn,bn
      call lis_solver_get_status(solver,status,ierr)
      call check_native_precon_f(ierr)
      if(status.ne.0) stop 1
      call lis_matvec(a,x,r,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_axpy(-1.0d0,b,r,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_nrm2(r,rn,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_nrm2(b,bn,ierr)
      call check_native_precon_f(ierr)
      if(.not.(bn.gt.0.0d0.and.rn/bn.le.1.0d-10)) stop 1
      end

      subroutine check_native_precon_f(ierr)
      implicit none
      LIS_INTEGER ierr
      if(ierr.ne.0)then
         write(*,*) 'FORTRAN PRECON FAIL ierr=',ierr
         stop 1
      endif
      end
#endif

#if !defined(USE_MPI) && !defined(COMPLEX) && !defined(LONG__DOUBLE)
C     Use two independent manufactured RHS, then test dependent RHS,
C     alias and width guards, zero budget and flexible callback errors.
      subroutine test_native_block_f(comm)
      implicit none
      LIS_INTEGER comm,ierr,i,j,n,steps,scalar(2),dirs,batches
      LIS_INTEGER data(2)
      LIS_MATRIX a
      LIS_VECTOR b(2),x(2),u,r,alias(2)
      LIS_REAL rel(2),value
      external block_precon_f

      n=24
      if(LIS_BLOCK_CG_MAX_RHS.ne.16) stop 1
      if(LIS_BLOCK_FGMRES_MAX_RHS.ne.8) stop 1
      if(LIS_BLOCK_FGMRES_MAX_RESTART.ne.64) stop 1
      call lis_matrix_create(comm,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_size(a,0,n,ierr)
      call check_native_precon_f(ierr)
      do i=1,n
         call lis_matrix_set_value(LIS_INS_VALUE,i,i,
     .        4.0d0,a,ierr)
         call check_native_precon_f(ierr)
         if(i.gt.1)then
            call lis_matrix_set_value(LIS_INS_VALUE,i,i-1,
     .           -1.0d0,a,ierr)
            call check_native_precon_f(ierr)
         endif
         if(i.lt.n)then
            call lis_matrix_set_value(LIS_INS_VALUE,i,i+1,
     .           -1.0d0,a,ierr)
            call check_native_precon_f(ierr)
         endif
      enddo
      call lis_matrix_set_type(a,LIS_MATRIX_CSR,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_assemble(a,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,u,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,r,ierr)
      call check_native_precon_f(ierr)
      do j=1,2
         call lis_vector_duplicate(a,b(j),ierr)
         call check_native_precon_f(ierr)
         call lis_vector_duplicate(a,x(j),ierr)
         call check_native_precon_f(ierr)
         do i=1,n
            value=sin(0.13d0*i*j)+cos(0.21d0*i+j)
            call lis_vector_set_value(LIS_INS_VALUE,i,value,u,ierr)
            call check_native_precon_f(ierr)
         enddo
         call lis_matvec(a,u,b(j),ierr)
         call check_native_precon_f(ierr)
      enddo
      call zero_native_block_f(x)
      call lis_solve_block_cg(a,2,b,x,100,1.0d-10,
     .     steps,scalar,rel,ierr)
      call check_native_precon_f(ierr)
      if(steps.lt.1) stop 1
      do j=1,2
         if(scalar(j).lt.0.or.steps+scalar(j).gt.100) stop 1
      enddo
      call certify_native_block_f(a,b,x,r,rel)
      call zero_native_block_f(x)
      call lis_solve_block_cg(a,2,b,x,0,1.0d-10,
     .     steps,scalar,rel,ierr)
      if(ierr.ne.4.or.steps.ne.0) stop 1
      if(any(scalar.ne.0)) stop 1
      if(any(abs(rel-1.0d0).gt.1.0d-13)) stop 1
C     Invalid width must be rejected before the handle array is read.
      call lis_solve_block_cg(a,17,b,x,100,1.0d-10,
     .     steps,scalar,rel,ierr)
      if(ierr.ne.1) stop 1
      alias(1)=b(1)
      alias(2)=x(2)
      call lis_solve_block_cg(a,2,b,alias,100,1.0d-10,
     .     steps,scalar,rel,ierr)
      if(ierr.ne.1) stop 1
      call lis_vector_copy(b(1),b(2),ierr)
      call check_native_precon_f(ierr)
      call lis_solve_block_cg(a,2,b,x,100,1.0d-10,
     .     steps,scalar,rel,ierr)
      call check_native_precon_f(ierr)
      if(steps.ne.0.or.any(scalar.le.0)) stop 1
      call certify_native_block_f(a,b,x,r,rel)
      write(*,*) 'FORTRAN BLOCK CG PASS'

C     Change upper diagonal to exercise a nonsymmetric system.
      do i=1,n-1
         call lis_matrix_psd_set_value(LIS_INS_VALUE,i,i+1,
     .        -0.5d0,a,ierr)
         call check_native_precon_f(ierr)
      enddo
      call lis_matrix_mark_values_changed(a,ierr)
      call check_native_precon_f(ierr)
      do j=1,2
         do i=1,n
            value=sin(0.13d0*i*j)+cos(0.21d0*i+j)
            call lis_vector_set_value(LIS_INS_VALUE,i,value,u,ierr)
            call check_native_precon_f(ierr)
         enddo
         call lis_matvec(a,u,b(j),ierr)
         call check_native_precon_f(ierr)
      enddo
      call zero_native_block_f(x)
      call lis_solve_block_fgmres(a,2,b,x,160,12,1.0d-10,
     .     dirs,batches,rel,ierr)
      call check_native_precon_f(ierr)
      if(dirs.lt.1.or.dirs.gt.160) stop 1
      if(batches.lt.1.or.batches.ge.dirs) stop 1
      call certify_native_block_f(a,b,x,r,rel)
      call zero_native_block_f(x)
      call lis_solve_block_fgmres(a,2,b,x,0,12,1.0d-10,
     .     dirs,batches,rel,ierr)
      if(ierr.ne.4.or.dirs.ne.0.or.batches.ne.0) stop 1
      if(any(abs(rel-1.0d0).gt.1.0d-13)) stop 1
      call lis_solve_block_fgmres(a,9,b,x,160,12,1.0d-10,
     .     dirs,batches,rel,ierr)
      if(ierr.ne.1) stop 1
      call lis_solve_block_fgmres(a,2,b,x,160,1,1.0d-10,
     .     dirs,batches,rel,ierr)
      if(ierr.ne.1) stop 1
      call lis_solve_block_fgmres(a,2,b,alias,160,12,1.0d-10,
     .     dirs,batches,rel,ierr)
      if(ierr.ne.1) stop 1
      write(*,*) 'FORTRAN BLOCK FGMRES PASS'

      data(1)=0
      data(2)=-1
      call lis_solve_block_fgmres_with_precon(
     .     a,2,b,x,160,12,1.0d-10,block_precon_f,data,
     .     dirs,batches,rel,ierr)
      call check_native_precon_f(ierr)
      if(data(1).ne.dirs.or.dirs.lt.1.or.dirs.gt.160) stop 1
      call certify_native_block_f(a,b,x,r,rel)
      call zero_native_block_f(x)
      data(1)=0
      data(2)=1
      call lis_solve_block_fgmres_with_precon(
     .     a,2,b,x,160,12,1.0d-10,block_precon_f,data,
     .     dirs,batches,rel,ierr)
      if(ierr.ne.6.or.data(1).ne.2) stop 1
      if(dirs.ne.0.or.batches.ne.0) stop 1
      write(*,*) 'FORTRAN BLOCK FGMRES CALLBACK PASS'

      do j=1,2
         call lis_vector_destroy(x(j),ierr)
         call check_native_precon_f(ierr)
         call lis_vector_destroy(b(j),ierr)
         call check_native_precon_f(ierr)
      enddo
      call lis_vector_destroy(u,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(r,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_destroy(a,ierr)
      call check_native_precon_f(ierr)
      end

      subroutine zero_native_block_f(x)
      implicit none
      LIS_VECTOR x(2)
      LIS_INTEGER j,ierr
      do j=1,2
         call lis_vector_set_all(0.0d0,x(j),ierr)
         call check_native_precon_f(ierr)
      enddo
      end

      subroutine certify_native_block_f(a,b,x,r,rel)
      implicit none
      LIS_MATRIX a
      LIS_VECTOR b(2),x(2),r
      LIS_REAL rel(2),rn,bn
      LIS_INTEGER j,ierr
      do j=1,2
         call lis_matvec(a,x(j),r,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_axpy(-1.0d0,b(j),r,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_nrm2(r,rn,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_nrm2(b(j),bn,ierr)
         call check_native_precon_f(ierr)
         if(.not.(bn.gt.0.0d0)) stop 1
         if(.not.(rn/bn.le.1.0d-10)) stop 1
         if(.not.(abs(rel(j)-rn/bn).le.1.0d-13)) stop 1
      enddo
      end

      subroutine block_precon_f(direction,v,z,data,ierr)
      implicit none
      LIS_INTEGER direction,data(2),ierr
      LIS_VECTOR v,z
      LIS_REAL scale
      if(direction.ne.data(1))then
         ierr=1
         return
      endif
      data(1)=data(1)+1
      if(direction.eq.data(2))then
         ierr=6
         return
      endif
      call lis_vector_copy(v,z,ierr)
      if(ierr.ne.0) return
      scale=1.0d0/(2.0d0+0.25d0*mod(direction,3))
      call lis_vector_scale(scale,z,ierr)
      end
#endif

#if !defined(USE_MPI) && !defined(COMPLEX) && !defined(LONG__DOUBLE)
      subroutine test_lobpcg_f(comm)
      implicit none
      LIS_INTEGER comm,ierr,n,i,j,k,it,data(2),limit
      LIS_MATRIX a,b
      LIS_VECTOR x(2),r,y
      LIS_REAL lam(2),res(2),phys(2),rn
      external lobpcg_precon_f,lobpcg_unset_f,lobpcg_zero_f
      n=4
      k=2
      limit=100
      call lis_matrix_create(comm,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_create(comm,b,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_size(a,0,n,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_size(b,0,n,ierr)
      call check_native_precon_f(ierr)
      do i=1,n
         call lis_matrix_set_value(LIS_INS_VALUE,i,i,
     .        2.0d0*i,a,ierr)
         call check_native_precon_f(ierr)
         call lis_matrix_set_value(LIS_INS_VALUE,i,i,
     .        2.0d0,b,ierr)
         call check_native_precon_f(ierr)
      enddo
      call lis_matrix_set_type(a,LIS_MATRIX_CSR,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_type(b,LIS_MATRIX_CSR,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_assemble(a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_assemble(b,ierr)
      call check_native_precon_f(ierr)
      do j=1,2
         call lis_vector_duplicate(a,x(j),ierr)
         call check_native_precon_f(ierr)
      enddo
      call lis_vector_duplicate(a,r,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_duplicate(a,y,ierr)
      call check_native_precon_f(ierr)
C     Exact independent starting modes, zero improvement budget.
      do j=1,2
         call lis_vector_set_all(0.0d0,x(j),ierr)
         call check_native_precon_f(ierr)
         call lis_vector_set_value(LIS_INS_VALUE,j,1.0d0,x(j),ierr)
         call check_native_precon_f(ierr)
      enddo
      call lis_gesolve_lobpcg(a,b,k,x,0,1.0d-10,lam,res,it,ierr)
      call check_native_precon_f(ierr)
      if(it.ne.0.or.abs(lam(1)-1.0d0).gt.1.0d-10.or.
     .   abs(lam(2)-2.0d0).gt.1.0d-10) stop 1
      call lis_gesolve_lobpcg_ex(a,b,k,x,0,1.0d-10,1.0d-10,
     .     lam,res,phys,it,ierr)
      call check_native_precon_f(ierr)
      do j=1,2
         call lis_matvec(a,x(j),r,ierr)
         call check_native_precon_f(ierr)
         call lis_matvec(b,x(j),y,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_axpy(-lam(j),y,r,ierr)
         call check_native_precon_f(ierr)
         call lis_vector_nrm2(r,rn,ierr)
         call check_native_precon_f(ierr)
         if(.not.(rn.le.1.0d-10.and.res(j).le.1.0d-10.and.
     .      phys(j).le.1.0d-10)) stop 1
      enddo
      k=LIS_LOBPCG_MAX_MODES+1
      call lis_gesolve_lobpcg(a,b,k,x,limit,1.0d-10,
     .     lam,res,it,ierr)
      if(ierr.ne.1) stop 1
C     Nontrivial start: test synchronous callback and error propagation.
      k=1
      data(1)=0
      data(2)=0
      call lis_vector_set_all(1.0d0,x(1),ierr)
      call check_native_precon_f(ierr)
      call lis_gesolve_lobpcg_ex_with_precon(a,b,k,x,limit,
     .     1.0d-10,1.0d-9,lobpcg_precon_f,data,lam,res,phys,it,ierr)
      call check_native_precon_f(ierr)
      if(it.lt.1.or.data(1).ne.it.or.
     .   abs(lam(1)-1.0d0).gt.1.0d-8.or.
     .   phys(1).gt.1.0d-9) stop 1
      data(1)=0
      data(2)=6
      call lis_vector_set_all(1.0d0,x(1),ierr)
      call check_native_precon_f(ierr)
      call lis_gesolve_lobpcg_with_precon(a,b,k,x,limit,
     .     1.0d-10,lobpcg_precon_f,data,lam,res,it,ierr)
      if(ierr.ne.6.or.data(1).ne.1) stop 1
C     Missing ierr is an error, even when the correction is valid.
      call lis_vector_set_all(1.0d0,x(1),ierr)
      call check_native_precon_f(ierr)
      call lis_gesolve_lobpcg_with_precon(a,b,k,x,limit,
     .     1.0d-10,lobpcg_unset_f,data,lam,res,it,ierr)
      if(ierr.ne.1.or.it.ne.0) stop 1
C     A zero correction must fail to expand the initial trial space.
C     This proves the callback output is used, not merely invoked.
      call lis_vector_set_all(1.0d0,x(1),ierr)
      call check_native_precon_f(ierr)
      call lis_gesolve_lobpcg_with_precon(a,b,k,x,limit,
     .     1.0d-10,lobpcg_zero_f,data,lam,res,it,ierr)
      if(ierr.ne.2.or.it.ne.0) stop 1
      write(*,'(a,i0)') 'FORTRAN LOBPCG CALLBACK INT',
     .     bit_size(it)
      do j=1,2
         call lis_vector_destroy(x(j),ierr)
         call check_native_precon_f(ierr)
      enddo
      call lis_vector_destroy(r,ierr)
      call check_native_precon_f(ierr)
      call lis_vector_destroy(y,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_destroy(a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_destroy(b,ierr)
      call check_native_precon_f(ierr)
      write(*,*) 'FORTRAN LOBPCG PASS'
      end

      subroutine lobpcg_precon_f(iter,mode,r,w,data,ierr)
      implicit none
      LIS_INTEGER iter,mode,data(2),ierr
      LIS_VECTOR r,w
      if(iter.ne.data(1).or.mode.ne.0)then
         ierr=1
         return
      endif
      data(1)=data(1)+1
      if(data(2).ne.0)then
         ierr=data(2)
         return
      endif
      call lis_vector_copy(r,w,ierr)
      end

      subroutine lobpcg_unset_f(iter,mode,r,w,data,ierr)
      implicit none
      LIS_INTEGER iter,mode,data(*),ierr,rc
      LIS_VECTOR r,w
      call lis_vector_copy(r,w,rc)
      call check_native_precon_f(rc)
C     Deliberately do not assign ierr.
      end

      subroutine lobpcg_zero_f(iter,mode,r,w,data,ierr)
      implicit none
      LIS_INTEGER iter,mode,data(*),ierr
      LIS_VECTOR r,w
      call lis_vector_set_all(0.0d0,w,ierr)
      end

      subroutine test_singularity_f(comm)
      implicit none
      LIS_INTEGER comm,ierr,n,capacity,labels(3),flags(3)
      LIS_INTEGER sizes(3),classes(3)
      LIS_INTEGER counts(LIS_SINGULAR_REPORT_COUNTS_V1)
      LIS_MATRIX a
      LIS_REAL defects(3),scale
      n=3
      capacity=3
      call lis_matrix_create(comm,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_size(a,0,n,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_value(LIS_INS_VALUE,1,1,1.0d0,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_value(LIS_INS_VALUE,1,2,-1.0d0,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_value(LIS_INS_VALUE,2,1,-1.0d0,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_value(LIS_INS_VALUE,2,2,1.0d0,a,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_set_type(a,LIS_MATRIX_CSR,ierr)
      call check_native_precon_f(ierr)
      call lis_matrix_assemble(a,ierr)
      call check_native_precon_f(ierr)
      labels=-9
      flags=-9
      sizes=-9
      classes=-9
      counts=-9
      defects=-9.0d0
      scale=-9.0d0
      capacity=2
      call lis_matrix_diagnose_singularity_v1(a,0.0d0,
     .     1.0d-12,1.0d-7,1.0d-10,capacity,labels,flags,
     .     sizes,defects,classes,counts,scale,ierr)
      if(ierr.ne.1.or.any(labels.ne.-9).or.any(flags.ne.-9)
     .   .or.any(counts.ne.-9).or.scale.ne.-9.0d0
     .   .or.any(sizes.ne.-9).or.any(classes.ne.-9)
     .   .or.any(defects.ne.-9.0d0)) stop 1
      capacity=3
      call lis_matrix_diagnose_singularity_v1(a,0.0d0,
     .     1.0d-12,1.0d-7,1.0d-10,capacity,labels,flags,
     .     sizes,defects,classes,counts,scale,ierr)
      call check_native_precon_f(ierr)
      if(counts(1).ne.3.or.counts(2).ne.2.or.
     .   any(counts(3:6).ne.1).or.any(counts(7:8).ne.0).or.
     .   counts(9).ne.2.or.counts(10).ne.0) stop 1
      if(labels(1).ne.0.or.labels(2).ne.0.or.labels(3).ne.1)
     .   stop 1
      if(flags(1).ne.0.or.flags(2).ne.0.or.flags(3).ne.
     .   LIS_SINGULAR_ZERO_ROW+LIS_SINGULAR_ZERO_COLUMN+
     .   LIS_SINGULAR_MISSING_DIAG+LIS_SINGULAR_ZERO_DIAG) stop 1
      if(sizes(1).ne.2.or.sizes(2).ne.1.or.sizes(3).ne.-9)
     .   stop 1
      if(any(classes(1:2).ne.LIS_SINGULAR_INDICATOR_EXACT).or.
     .   classes(3).ne.-9.or.any(defects(1:2).ne.0.0d0).or.
     .   defects(3).ne.-9.0d0.or.scale.ne.2.0d0) stop 1
C     Invalid tolerance must leave the preceding successful report intact.
      call lis_matrix_diagnose_singularity_v1(a,0.0d0,
     .     -1.0d0,1.0d-7,1.0d-10,capacity,labels,flags,
     .     sizes,defects,classes,counts,scale,ierr)
      if(ierr.ne.1.or.counts(2).ne.2.or.scale.ne.2.0d0) stop 1
      if(any(labels.ne.(/0,0,1/)).or.sizes(1).ne.2.or.
     .   sizes(2).ne.1.or.sizes(3).ne.-9.or.
     .   any(classes(1:2).ne.LIS_SINGULAR_INDICATOR_EXACT)
     .   .or.any(defects(1:2).ne.0.0d0)) stop 1
      write(*,'(a,i0)') 'FORTRAN SINGULARITY INT',
     .     bit_size(capacity)
      call lis_matrix_destroy(a,ierr)
      call check_native_precon_f(ierr)
      write(*,*) 'FORTRAN SINGULARITY PASS'
      end
#endif
