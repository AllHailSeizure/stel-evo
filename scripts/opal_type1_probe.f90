program driver
  use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
  implicit none
  integer :: id,ios
  real(8) :: z,x,logt,logr,t6,r,direct,wrapped,temp,rho
  real :: zz,xx,tt,rr
  character(4096) :: datafile
  call get_command_argument(1,datafile)
  do
    read(*,*,iostat=ios) id,z,x,logt,logr
    if (ios/=0) exit
    temp=10d0**logt
    rho=10d0**(logr+3d0*logt-18d0)
    t6=temp*1d-6
    r=rho/(t6*t6*t6)
    zz=real(z);xx=real(x);tt=real(t6);rr=real(r)
    call init_opal_type1(z,x)
    call opacgn93(zz,xx,tt,rr,trim(datafile),.false.,direct)
    call eval_opal_type1(z,x,t6,r,wrapped,trim(datafile),.false.,.false.)
    if (.not.ieee_is_finite(direct).or..not.ieee_is_finite(wrapped)) error stop 3
    write(*,'(a,1x,i8,1x,2(es25.16,1x),f8.3)') 'RESULT',id,direct,wrapped,wrapped
  enddo
end program
