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


C     Check the scalar arguments of the Fortran matrix functions, and
C     lis_vector_gather and lis_vector_scatter.

      implicit none

#include "lisf.h"

      integer nmax
      parameter (nmax = 12)
      LIS_INTEGER i,n,ln,is,ie,ierr,nbad
      LIS_INTEGER comm
      LIS_MATRIX A,B,C,D,E
      LIS_VECTOR x
      LIS_SCALAR s,two,v(nmax),w(nmax)

      call lis_initialize(ierr)
      comm = LIS_COMM_WORLD
      n = nmax
      ln = 0
      nbad = 0
      s = 0.5d0
      two = 2.0d0

      call create(comm,n,LIS_MATRIX_DNS,A)
      call create(comm,n,LIS_MATRIX_DNS,B)
      call create(comm,n,LIS_MATRIX_DNS,C)
      call create(comm,n,LIS_MATRIX_CSR,D)
      call create(comm,n,LIS_MATRIX_CSR,E)

C     B = s*A + B, so the row sums are 1.5*i
      call lis_matrix_axpy(s,A,B,ierr)
      call checksum(B,n,1.5d0,0.0d0,'lis_matrix_axpy',nbad)

C     B = A + s*B, so the row sums are 1.75*i
      call lis_matrix_xpay(s,A,B,ierr)
      call checksum(B,n,1.75d0,0.0d0,'lis_matrix_xpay',nbad)

C     C = s*A + B
      call lis_matrix_axpyz(s,A,B,C,ierr)
      call checksum(C,n,2.25d0,0.0d0,'lis_matrix_axpyz',nbad)

C     A = A - s*I
      call lis_matrix_shift_diagonal(A,s,ierr)
      call checksum(A,n,1.0d0,-0.5d0,'lis_matrix_shift_diagonal',
     .     nbad)

C     D = D - 2*E
      call lis_matrix_shift_matrix(D,E,two,ierr)
      call checksum(D,n,-1.0d0,0.0d0,'lis_matrix_shift_matrix',
     .     nbad)

C     Every process gets all the values, and gives back its own ones
      call lis_vector_duplicate(A,x,ierr)
      call lis_vector_get_range(x,is,ie,ierr)
      do i=1,n
         v(i) = i*1.0d0
         w(i) = 0.0d0
      enddo
      call lis_vector_scatter(v,x,ierr)
      call lis_vector_gather(x,w,ierr)
      do i=1,n
         if (abs(w(i)-v(i)) .gt. 1.0d-12) then
            write(*,*) 'lis_vector_gather: wrong value at ',i
            nbad = nbad + 1
            exit
         endif
      enddo

      call lis_vector_destroy(x,ierr)
      call lis_matrix_destroy(A,ierr)
      call lis_matrix_destroy(B,ierr)
      call lis_matrix_destroy(C,ierr)
      call lis_matrix_destroy(D,ierr)
      call lis_matrix_destroy(E,ierr)
      call lis_finalize(ierr)
      if (nbad .ne. 0) stop 1
      end

C     Row i holds i-1 on the diagonal and 1 in the last column, or n in
C     the last row, so that the sum of row i is i
      subroutine create(comm,n,mtype,A)
      implicit none
#include "lisf.h"
      LIS_INTEGER comm,mtype,n,i,is,ie,ln,ierr
      LIS_MATRIX A
      LIS_SCALAR v

      ln = 0
      call lis_matrix_create(comm,A,ierr)
      call lis_matrix_set_size(A,ln,n,ierr)
      call lis_matrix_get_range(A,is,ie,ierr)
      do i=is,ie-1
         if (i .lt. n) then
            v = (i-1)*1.0d0
            call lis_matrix_set_value(LIS_INS_VALUE,i,i,v,A,ierr)
            v = 1.0d0
         else
            v = n*1.0d0
         endif
         call lis_matrix_set_value(LIS_INS_VALUE,i,n,v,A,ierr)
      enddo
      call lis_matrix_set_type(A,mtype,ierr)
      call lis_matrix_assemble(A,ierr)
      end

C     Check that the sum of row i is a*i + b
      subroutine checksum(A,n,fa,fb,name,nbad)
      implicit none
#include "lisf.h"
      LIS_INTEGER n,nbad,i,is,ie,ierr
      LIS_MATRIX A
      LIS_VECTOR x,y
      LIS_SCALAR one,v
      double precision fa,fb
      character*(*) name

      one = 1.0d0
      call lis_vector_duplicate(A,x,ierr)
      call lis_vector_duplicate(A,y,ierr)
      call lis_vector_set_all(one,x,ierr)
      call lis_matvec(A,x,y,ierr)
      call lis_vector_get_range(y,is,ie,ierr)
      do i=is,ie-1
         call lis_vector_get_value(y,i,v,ierr)
         if (abs(v-(fa*i+fb)) .gt. 1.0d-10) then
            write(*,*) name,': wrong value in row ',i
            nbad = nbad + 1
            exit
         endif
      enddo
      call lis_vector_destroy(x,ierr)
      call lis_vector_destroy(y,ierr)
      end
