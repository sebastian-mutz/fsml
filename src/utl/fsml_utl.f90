module fsml_utl

! |--------------------------------------------------------------------|
! | fsml - fortran statistics and machine learning library             |
! |                                                                    |
! | about                                                              |
! | -----                                                              |
! | Utilities/helper module.                                           |
! |                                                                    |
! | license : MIT                                                      |
! | author  : Sebastian G. Mutz (sebastian@sebastianmutz.com)          |
! |--------------------------------------------------------------------|

! FORD
!! Utilities/helper module.

  ! load modules
  use :: fsml_ini, only: wp, i4, &
                       & ieee_quiet_nan, ieee_is_nan, &
                       & ieee_value, ieee_negative_inf, &
                       & chol

  ! basic options
  implicit none
  private

  ! solvers
  public :: s_utl_cholesky_solve
  ! dst support procedures
  public :: f_utl_genz_integral, f_utl_halton, f_utl_radical_inv, f_utl_prime, &
          & f_utl_log1p
  ! public procedures for data type conversion
  public :: f_utl_r2c, f_utl_i2c, f_utl_c2r
  ! NaN handling and similar
  public :: f_utl_assign_nan, f_utl_is_nan, f_utl_assign_ninf

contains


! ==================================================================== !
! -------------------------------------------------------------------- !
pure function s_utl_cholesky_solve(a, b, n) result(x)

! ==== Description
!! Solve a * x = b for x using Cholesky factor returned by stdlib's chol().
!! a : (n,n) symmetric positive-definite
!! b : (n)

! ==== Declarations
  integer(i4), intent(in)  :: n      !! length of vectors
  real(wp)   , intent(in)  :: a(n,n) !! input square matrix, symmetric positive-definite
  real(wp)   , intent(in)  :: b(n)   !! input right-hand side vector (n)
  real(wp)                 :: x(n)   !! output solution vector (n)
  real(wp)                 :: c(n,n) !! lower-triangular Cholesky factor of a
  real(wp)                 :: s      !! temporary accumulator for partial sums in substitutions
  integer(i4)              :: i, j   !! loop indices for rows and columns

! ==== Instructions

  ! compute lower-triangular Cholesky factor c such that a = c * transpose(c)
  c = chol(a, lower = .true., other_zeroed = .true.)

  ! forward substitution: c * y = b  ->  y
  i = 1
  s = b(i)
  x(i) = s / c(i, i)
  do i = 2, n
     s = b(i)
     do j = 1, i - 1
        s = s - c(i, j) * x(j)
     enddo
  x(i) = s / c(i, i)
  enddo

  ! backward substitution: transpose(c) * x = y  ->  x
  i = n
  s = x(i)
  x(i) = s / c(i, i)
  do i = n-1, 1, -1
     s = x(i)
     do j = i + 1, n
        s = s - c(j, i) * x(j)
     enddo
     x(i) = s / c(i, i)
  enddo

end function s_utl_cholesky_solve


! ==================================================================== !
! -------------------------------------------------------------------- !
pure function f_utl_genz_integral(values) result(fx)

! ==== Description
!! General Genz integration estimate:
!!
!! Combines independent randomised integration replicate estimates.
!!
!! The integral estimate is calculated as:
!!
!!   fx = mean(values).
!!
!! The returned error estimate is not a rigorous integration error
!! bound.

! ==== Declarations
  real(wp), intent(in)            :: values(:) !! independent replicate estimates
  real(wp)                        :: fx        !! resulting integral estimate
  real(wp)                        :: variance  !! sample variance of replicate estimates
  integer(i4)                     :: n_rep     !! number of independent replicates
  integer(i4)                     :: i         !! loop index

! ==== Instructions

  ! get number of independent replicates
  n_rep = size(values)

  ! reject empty input
  if (n_rep .lt. 1) then
     fx = f_utl_assign_nan()
     return
  endif

  ! calculate mean replicate estimate
  fx = sum(values)/real(n_rep,wp)

  ! return zero error for a single replicate
  if (n_rep .eq. 1) then
     return
  endif

  ! calculate sample variance
  variance = 0.0_wp

  do i = 1, n_rep
     variance = variance + (values(i)-fx)**2
  enddo

  ! apply sample variance correction
  variance = variance/real(n_rep-1,wp)

end function f_utl_genz_integral


! ==================================================================== !
! -------------------------------------------------------------------- !
pure subroutine f_utl_halton(n_samples, shifts, points)

! ==== Description
!! Halton sequence generator:
!!
!! Generates randomly shifted multidimensional Halton points.
!!
!! Each dimension uses a different prime base.
!!
!! The random shift is applied using:
!!
!!   u(j,i) = modulo(phi_base(i)+shift(j),1).
!!
!! The resulting points are contained in the open unit hypercube.

! ==== Declarations
  integer(i4), intent(in) :: n_samples !! number of integration points
  real(wp), intent(in)    :: shifts(:)  !! random shift for each dimension
  real(wp), intent(out)   :: points(:,:) !! resulting Halton points
  real(wp)                :: value     !! shifted Halton coordinate
  integer(i4)             :: n_dim     !! number of dimensions
  integer(i4)             :: i         !! point index
  integer(i4)             :: j         !! dimension index
  integer(i4)             :: base      !! prime base for current dimension

! ==== Instructions

  ! get number of dimensions
  n_dim = size(shifts)

  ! generate Halton coordinates for each dimension
  do j = 1, n_dim

     ! obtain prime base for current dimension
     base = f_utl_prime(j)

     ! generate coordinates in current dimension
     do i = 1, n_samples

        ! calculate radical inverse and apply random shift
        value = modulo(f_utl_radical_inv(i,base)+shifts(j),1.0_wp)

        ! keep coordinate strictly inside the unit interval
        points(j,i) = max(nearest(0.0_wp,1.0_wp), &
                      & min(nearest(1.0_wp,-1.0_wp),value))

     enddo
  enddo

end subroutine f_utl_halton


! ==================================================================== !
! -------------------------------------------------------------------- !
pure function f_utl_radical_inv(idx, base) result(val)

! ==== Description
!! Radical inverse:
!!
!! Calculates the radical inverse of an integer in the specified base.
!!
!! If the base-b representation of index is:
!!
!!   index = d(0)+d(1)*b+d(2)*b**2+...
!!
!! The radical inverse is:
!!
!!   val = d(0)/b+d(1)/b**2+d(2)/b**3+...

! ==== Declarations
  integer(i4), intent(in) :: idx    !! integer sequence index
  integer(i4), intent(in) :: base   !! number base
  real(wp)                :: val    !! resulting radical inverse
  real(wp)                :: factor !! current positional fraction
  integer(i4)             :: k      !! working sequence index
  integer(i4)             :: digit  !! current base digit

! ==== Instructions

  ! initialise radical inverse
  val = 0.0_wp

  ! initialise positional fraction
  factor = 1.0_wp/real(base,wp)

  ! initialise working index
  k = idx

  ! calculate radical inverse from base digits
  do while (k .gt. 0)

     ! extract least significant base digit
     digit = modulo(k,base)

     ! accumulate digit contribution
     val = val + real(digit,wp)*factor

     ! remove extracted digit
     k = k/base

     ! advance positional fraction
     factor = factor/real(base,wp)

  enddo

end function f_utl_radical_inv


! ==================================================================== !
! -------------------------------------------------------------------- !
pure function f_utl_prime(idx) result(prime)

! ==== Description
!! Prime number generator:
!!
!! Returns the idx-th prime number.
!!
!! The prime numbers are used as bases for the multidimensional
!! Halton sequence.

! ==== Declarations
  integer(i4), intent(in) :: idx       !! requested prime number index
  integer(i4)             :: prime     !! resulting prime number
  integer(i4)             :: candidate !! current candidate number
  integer(i4)             :: cnt       !! number of primes found
  integer(i4)             :: divisor   !! trial divisor
  logical                 :: is_prime  !! indicates whether candidate is prime

! ==== Instructions

  ! initialise prime search
  candidate = 1_i4
  cnt       = 0_i4

  ! continue until requested prime is found
  do while (cnt .lt. idx)

     ! advance to next candidate
     candidate = candidate + 1_i4

     ! assume candidate is prime
     is_prime = .true.

     ! test candidate divisors
     do divisor = 2_i4, int(sqrt(real(candidate,wp)),i4)

        ! reject candidate if divisible
        if (modulo(candidate,divisor) .eq. 0_i4) then
           is_prime = .false.
           exit
        endif

     enddo

     ! count candidate when prime
     if (is_prime) cnt = cnt + 1_i4

  enddo

  ! return requested prime
  prime = candidate

end function f_utl_prime


! ==================================================================== !
! -------------------------------------------------------------------- !
function f_utl_r2c(r) result(c)

! ==== Description
!! Convert real to char.

! ==== Declarations
  real(wp), intent(in) :: r
  character(len=256)   :: c

! ==== Instructions
  write(c, '(F7.2)') r
  c = adjustl(c)

end function f_utl_r2c


! ==================================================================== !
! -------------------------------------------------------------------- !
function f_utl_i2c(i) result(c)

! ==== Description
!! Convert integer to char.

! ==== Declarations
  integer(i4), intent(in) :: i
  character(len=256)      :: c

! ==== Instructions
  write(c, '(I3)') i
  c = adjustl(c)

end function f_utl_i2c


! ==================================================================== !
! -------------------------------------------------------------------- !
function f_utl_c2r(c) result(r)

! ==== Description
!! Converts char to real.

! ==== Declarations
  character(len=*), intent(in) :: c
  real(wp)                     :: r

! ==== Instructions
  read(c, *) r

end function f_utl_c2r


! ==================================================================== !
! -------------------------------------------------------------------- !
pure elemental function f_utl_assign_nan() result(x)

! ==== Description
!! Return quiet NaN.

! ==== Declarations
  real(wp) :: x

! ==== Instructions
  x = ieee_value(0.0_wp, ieee_quiet_nan)

end function f_utl_assign_nan


! ==================================================================== !
! -------------------------------------------------------------------- !
pure function f_utl_is_nan(x) result(res)

! ==== Description
!! Returns true if is NaN.

! ==== Declarations
  real(wp), intent(in) :: x
  logical              :: res

! ==== Instructions
  res = ieee_is_nan(x)

end function f_utl_is_nan


! ==================================================================== !
! -------------------------------------------------------------------- !
pure elemental function f_utl_assign_ninf() result(x)

! ==== Description
!! Return negative infinity.

! ==== Declarations
  real(wp) :: x

! ==== Instructions
  x = ieee_value(0.0_wp, ieee_negative_inf)

end function f_utl_assign_ninf


! ==================================================================== !
! -------------------------------------------------------------------- !
pure elemental function f_utl_log1p(x) result(fx)

! ==== Description
!! Computes log(1 + x) accurately for small |x|.
!! Uses the identity log(1+x) = x * log(w) / (w - 1), w = 1 + x,
!! which cancels the rounding error made when forming w.

! ==== Declarations
  real(wp), intent(in) :: x   !! argument (x >= -1)
  real(wp)             :: w   !! 1 + x
  real(wp)             :: fx

! ==== Instructions

  if (x .lt. -1.0_wp) then
     fx = ieee_value(0.0_wp, ieee_quiet_nan)
  elseif (x .eq. -1.0_wp) then
     fx = ieee_value(0.0_wp, ieee_negative_inf)
  elseif (x .gt. huge(1.0_wp)) then
     fx = x
  else
     w = 1.0_wp + x
     if (w .eq. 1.0_wp) then
        fx = x
     else
        fx = log(w) * x / (w - 1.0_wp)
     endif
  endif

end function f_utl_log1p


end module fsml_utl
