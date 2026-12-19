module fsml_err
!
! |--------------------------------------------------------------------|
! | fsml - fortran statistics and machine learning library             |
! |                                                                    |
! | about                                                              |
! | -----                                                              |
! | Errors handling.                                                   |
! |                                                                    |
! | license : MIT                                                      |
! | author  : Sebastian G. Mutz (sebastian@sebastianmutz.com)          |
! |--------------------------------------------------------------------|

! FORD
!! Module for everything related to error handling.

  ! load modules
  use :: fsml_ini, only: std_e

  ! basic options
  implicit none
  private

  ! declare public
  public :: fsml_error, s_err_print
  public :: fsml_warning, s_err_warn

! ==== Declarations

  ! error messages
  character(len=128), parameter :: fsml_error(5) = [ character(len=128) ::   &
                                  & "Argument value out of valid&
                                  & range. Returning NaN/sentinel.",&
                                  & "Argument value not in list&
                                  & of valid options. Returning NaN/sentinel.",&
                                  & "Passed array has invalid&
                                  & dimensions. Returning NaN/sentinel.",&
                                  & "Passed array has invalid&
                                  & size. Returning NaN/sentinel.",&
                                  & "Passed variable contains invalid&
                                  & value(s). Returning NaN/sentinel."]
  ! warning messages
  character(len=128), parameter :: fsml_warning(1) = [ character(len=128) :: &
                                  & "NaN/sentinel returned. Convergence may not have been &
                                  & reached in bisection iterations." ]

contains

! ==================================================================== !
! -------------------------------------------------------------------- !
subroutine s_err_print(error)

! ==== Description
!! Prints error message in specific format.

! ==== Declarations
  character(len=*), intent(in) :: error
  character(len=256)           :: fstring

! ==== Instructions
  fstring = "[fsml error] " // trim(error)
!   fstring = fg_color_magenta // "[fsml error] " //  style_reset // &
!             trim(error) // fg_color_blue //  " (" //&
!           & trim(f_utl_r2c(c_sentinel_r)) // ")" // style_reset
  write(std_e, '(A)') trim(fstring)

end subroutine s_err_print

! ==================================================================== !
! -------------------------------------------------------------------- !
subroutine s_err_warn(warning)

! ==== Description
!! Prints warning message in specific format.

! ==== Declarations
  character(len=*), intent(in) :: warning
  character(len=256)           :: fstring

! ==== Instructions
  fstring = "[fsml warning] " // trim(warning)
!   fstring = fg_color_magenta // "[fsml warning] " //  style_reset // &
!             trim(warning) // fg_color_blue //  " (" //&
!           & trim(f_utl_r2c(c_sentinel_r)) // ")" // style_reset
  write(std_e, '(A)') trim(fstring)

end subroutine s_err_warn

end module fsml_err
