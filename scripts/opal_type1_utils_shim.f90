module utils_lib
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
contains
  logical function is_bad(v)
    real(8), intent(in) :: v
    is_bad=.not.ieee_is_finite(v)
  end function
  subroutine mesa_error(filename,line)
    character(*),intent(in) :: filename
    integer,intent(in) :: line
    write(*,*) 'ORIGINAL_MESA_ERROR ', filename,line
    error stop 2
  end subroutine
end module
