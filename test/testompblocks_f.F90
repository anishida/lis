! Test the actual Fortran initialization path used by applications such as Yelmo.
program fixed_blocks_fortran
  implicit none
#include "lisf.h"
  LIS_VECTOR x,y
  LIS_INTEGER ierr,n,i,comm
  LIS_SCALAR dot
  character(1024) output
  n=40001
  comm=LIS_COMM_WORLD
  call lis_initialize(ierr)
  if(ierr/=0) stop 1
  call lis_vector_create(comm,x,ierr)
  if(ierr/=0) stop 2
  call lis_vector_create(comm,y,ierr)
  if(ierr/=0) stop 3
  call lis_vector_set_size(x,0,n,ierr)
  if(ierr/=0) stop 4
  call lis_vector_set_size(y,0,n,ierr)
  if(ierr/=0) stop 5
  do i=1,n
    call lis_vector_set_value(LIS_INS_VALUE,i,sin(.11d0*i),x,ierr)
    if(ierr/=0) stop 6
    call lis_vector_set_value(LIS_INS_VALUE,i,cos(.05d0*i)+.001d0*i,y,ierr)
    if(ierr/=0) stop 7
  end do
  call lis_vector_dot(x,y,dot,ierr)
  if(ierr/=0) stop 8
  call get_command_argument(1,output)
  open(unit=20,file=trim(output),status='replace',access='stream',form='unformatted')
  write(20) dot
  close(20)
  call lis_vector_destroy(x,ierr)
  call lis_vector_destroy(y,ierr)
  call lis_finalize(ierr)
end program fixed_blocks_fortran
