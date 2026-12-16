module fsml_dst

! |--------------------------------------------------------------------|
! | fsml - fortran statistics and machine learning library             |
! |                                                                    |
! | about                                                              |
! | -----                                                              |
! | Module for statistical distributions.                              |
! |                                                                    |
! | license : MIT                                                      |
! | author  : Sebastian G. Mutz (sebastian@sebastianmutz.com)          |
! |--------------------------------------------------------------------|

! FORD
!! Statistical distribution module. Common parameterisation and mathematical
!! notation is used. Additional parameters are sometimes added to enhance functionality.

  ! load modules
  use :: fsml_ini, only: wp, i4, cholesky, ieee_is_finite, linalg_state_type
  use :: fsml_err, only: s_err_print, s_err_warn, fsml_error, fsml_warning
  use :: fsml_con, only: c_eps, c_pi, c_bisect_i, c_conv_tol
  use :: fsml_utl, only: f_utl_assign_nan, f_utl_is_nan, &
                       & f_utl_assign_ninf, f_utl_log1p, &
                       & f_utl_halton, f_utl_genz_integral

  ! basic options
  implicit none
  private

  ! declare public procedures
  public :: f_dst_norm_pdf, f_dst_norm_pdf_core, f_dst_norm_logpdf_core
  public :: f_dst_norm_cdf, f_dst_norm_cdf_core
  public :: f_dst_norm_ppf, f_dst_norm_ppf_core
  public :: f_dst_t_pdf, f_dst_t_pdf_core, f_dst_t_logpdf_core
  public :: f_dst_t_cdf, f_dst_t_cdf_core
  public :: f_dst_t_ppf, f_dst_t_ppf_core
  public :: f_dst_gamma_pdf, f_dst_gamma_pdf_core, f_dst_gamma_logpdf_core
  public :: f_dst_gamma_cdf, f_dst_gamma_cdf_core
  public :: f_dst_gamma_ppf, f_dst_gamma_ppf_core
  public :: f_dst_exp_pdf, f_dst_exp_pdf_core
  public :: f_dst_exp_cdf, f_dst_exp_cdf_core
  public :: f_dst_exp_ppf, f_dst_exp_ppf_core
  public :: f_dst_chi2_pdf, f_dst_chi2_pdf_core, f_dst_chi2_logpdf_core
  public :: f_dst_chi2_cdf, f_dst_chi2_cdf_core
  public :: f_dst_chi2_ppf, f_dst_chi2_ppf_core
  public :: f_dst_f_pdf, f_dst_f_pdf_core, f_dst_f_logpdf_core
  public :: f_dst_f_cdf, f_dst_f_cdf_core
  public :: f_dst_f_ppf, f_dst_f_ppf_core
  public :: f_dst_gpd_pdf, f_dst_gpd_pdf_core, f_dst_gpd_logpdf_core
  public :: f_dst_gpd_cdf, f_dst_gpd_cdf_core
  public :: f_dst_gpd_ppf, f_dst_gpd_ppf_core
  public :: f_dst_logistic_pdf, f_dst_logistic_pdf_core, f_dst_logistic_logpdf_core
  public :: f_dst_logistic_cdf, f_dst_logistic_cdf_core
  public :: f_dst_logistic_ppf, f_dst_logistic_ppf_core
  public :: f_dst_llogistic_pdf, f_dst_llogistic_pdf_core, f_dst_llogistic_logpdf_core
  public :: f_dst_llogistic_cdf, f_dst_llogistic_cdf_core
  public :: f_dst_llogistic_ppf, f_dst_llogistic_ppf_core
  public :: f_dst_mvnorm_pdf, f_dst_mvnorm_pdf_core, f_dst_mvnorm_logpdf_core
  public :: f_dst_mvnorm_cdf, f_dst_mvnorm_cdf_core

  ! additional core features; only exposed in fsml_dst
  public :: f_dst_gammai_core, f_dst_betai_core

contains

! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_norm_pdf(x, mu, sigma, logscale) result(fx)

! ==== Description
!! Impure wrapper function for `f_dst_norm_pdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: x          !! sample position
  real(wp), intent(in), optional :: mu         !! distribution location (mean)
  real(wp), intent(in), optional :: sigma      !! distribution dispersion/scale (standard deviation)
  logical , intent(in), optional :: logscale   !! true returns log densities
  real(wp)                       :: mu_w       !! final value of mu
  real(wp)                       :: sigma_w    !! final value of sigma
  logical                        :: logscale_w !! final value of logscale
  real(wp)                       :: fx

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sigma = 1, overwrite if specified
  sigma_w = 1.0_wp
  if (present(sigma)) sigma_w = sigma

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale

  ! check if sigma value is valid
  if (sigma_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

! ---- compute PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_norm_logpdf_core(x, mu_w, sigma_w)
  else
     fx = f_dst_norm_pdf_core(x, mu_w, sigma_w)
  endif

end function f_dst_norm_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_norm_pdf_core(x, mu, sigma) result(fx)

! ==== Description
!! Probability density function for normal distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: mu      !! distribution location (mean)
  real(wp), intent(in) :: sigma   !! distribution dispersion/scale (standard deviation)
  real(wp)             :: z       !! z-score
  real(wp)             :: fx

! ==== Instructions

! ---- compute PDF

  ! compute z-score
  z = (x - mu) / sigma

  ! calculate probability/fx
  fx = (1.0_wp / (sigma * sqrt(2.0_wp * c_pi))) * exp( -0.5_wp * (z * z) )

end function f_dst_norm_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_norm_logpdf_core(x, mu, sigma) result(lfx)

! ==== Description
!! Log probability density function for normal distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: mu      !! distribution location (mean)
  real(wp), intent(in) :: sigma   !! distribution dispersion/scale (standard deviation)
  real(wp)             :: z       !! z-score
  real(wp)             :: lfx

! ==== Instructions

! ---- compute log PDF

  ! compute z-score
  z = (x - mu) / sigma

  ! calculate log probability/lfx
  lfx = -0.5_wp * (z * z + log(2.0_wp * c_pi)) - log(sigma)

end function f_dst_norm_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_norm_cdf(x, mu, sigma, tail) result(p)

! ==== Description
!! Impure wrapper function for `f_dst_norm_cdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)        , intent(in)           :: x       !! sample position
  real(wp)        , intent(in), optional :: mu      !! distribution location (mean)
  real(wp)        , intent(in), optional :: sigma   !! distribution dispersion/scale (standard deviation)
  character(len=*), intent(in), optional :: tail    !! tail options
  real(wp)                               :: mu_w    !! final value of mu
  real(wp)                               :: sigma_w !! final value of sigma
  character(len=16)                      :: tail_w  !! final tail option
  real(wp)                               :: p       !! returned probability integral

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sigma = 1, overwrite if specified
  sigma_w = 1.0_wp
  if (present(sigma)) sigma_w = sigma

  ! assume left-tailed, overwrite if specified
  tail_w = "left"
  if (present(tail)) tail_w = tail

  ! check if sigma value is valid
  if (sigma_w .le. 0.0_wp) then
     ! write error message and assign NaN value if value invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if tail options are valid
  if (tail_w .ne. "left" .and. tail_w .ne. "right" .and. &
     &tail_w .ne. "two" .and. tail_w .ne. "confidence") then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(2))
     p = f_utl_assign_nan()
     return
  endif

! ---- compute CDF

  ! call pure function to calculate probability integral
  p = f_dst_norm_cdf_core(x, mu_w, sigma_w, tail_w)

end function f_dst_norm_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_norm_cdf_core(x, mu, sigma, tail) result(p)

! ==== Description
!! Cumulative distribution function for normal distribution.

! ==== Declarations
  real(wp)        , intent(in) :: x       !! sample position
  real(wp)        , intent(in) :: mu      !! distribution location (mean)
  real(wp)        , intent(in) :: sigma   !! distribution dispersion/scale (standard deviation)
  character(len=*), intent(in) :: tail    !! tail options
  real(wp)                     :: z       !! z-score
  real(wp)                     :: p       !! returned probability integral

! ==== Instructions

! ---- compute CDF

  ! compute z-score
  z = (x - mu) / (sigma * sqrt(2.0_wp))

  ! compute integral (left tailed)
  p = 0.5_wp * (1.0_wp + erf(z))

  ! tail options
  ! NOTE: alternatively, compare z to 0.0 instead of x to mu
  select case(tail)
    ! left-tailed; P(z<x)
     case("left")
        p = p
     ! right-tailed; P(z>x)
     case("right")
        p = 1.0_wp - p
     ! two-tailed
     case("two")
        if (x .gt. mu) then
           p = 2.0_wp * (1.0_wp - p)
        elseif (x .le. mu) then
           p = 2.0_wp * p
        endif
     ! confidence interval
     case("confidence")
        if (x .gt. mu) then
           p = 1.0_wp - 2.0_wp * (1.0_wp - p)
        elseif (x .le. mu) then
           p = 1.0_wp - 2.0_wp * p
        endif
   end select

end function f_dst_norm_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_norm_ppf(p, mu, sigma) result(x)

! ==== Description
!! Impure wrapper function for `f_dst_norm_ppf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)   , intent(in)           :: p       !! probability between 0.0 - 1.0
  real(wp)   , intent(in), optional :: mu      !! distribution location (mean)
  real(wp)   , intent(in), optional :: sigma   !! distribution dispersion/scale (standard deviation)
  real(wp)                          :: mu_w    !! final value of mu
  real(wp)                          :: sigma_w !! final value of sigma
  real(wp)                          :: x       !! sample position

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sigma = 1, overwrite if specified
  sigma_w = 1.0_wp
  if (present(sigma)) sigma_w = sigma

  ! check if sigma value is valid
  if (sigma_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if p value is valid
  if (p .gt. 1.0_wp .or. p .lt. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

! ---- compute PPF

  ! call pure function to calculate x
  x = f_dst_norm_ppf_core(p, mu_w, sigma_w)

  ! issue warning in case of suspicious result
  if (f_utl_is_nan(x)) call s_err_warn(fsml_warning(1))

end function f_dst_norm_ppf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_norm_ppf_core(p, mu, sigma) result(x)

! ==== Description
!! Percent point function/quantile function for normal distribution.

! ==== Declarations
  real(wp)   , intent(in) :: p                  !! probability between 0.0 - 1.0
  real(wp)   , intent(in) :: mu                 !! distribution location (mean)
  real(wp)   , intent(in) :: sigma              !! distribution dispersion/scale (standard deviation)
  integer(i4), parameter  :: i_max = c_bisect_i !! max. number of iterations
  real(wp)   , parameter  :: tol = c_conv_tol   !! p deviation tolerance
  real(wp)                :: a, b               !! section bounds for bisection algorithm
  real(wp)                :: x_mid, p_mid       !! x and p mid points in bisection algorithm
  integer(i4)             :: i                  !! for iteration
  real(wp)                :: x                  !! sample position

! ==== Instructions

! ---- compute PPF

  ! set initial section
  a = -20.0_wp
  b = 20.0_wp

  ! iteratively refine with bisection method
  do i = 1, i_max
     x_mid = 0.5_wp * (a + b)
     ! difference between passed p and new mid point p
     p_mid = f_dst_norm_cdf_core(x_mid, mu=0.0_wp, sigma=1.0_wp, tail="left") - p
     ! check if difference is acceptable, update section if not
     if (abs(p_mid) .lt. tol) then
        ! pass final x value and adjust for mu and sigma
        x = mu + sigma * x_mid
        return
     elseif (p_mid .lt. 0.0_wp) then
        a = x_mid
     else
        b = x_mid
     endif
  enddo

  ! if x not found in iterations, pass NaN
  if (i .ge. i_max) x = f_utl_assign_nan()

end function f_dst_norm_ppf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_t_pdf(x, df, mu, sigma, logscale) result(fx)

! ==== Description
!! Impure wrapper function for `f_dst_t_pdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: x          !! sample position
  real(wp), intent(in)           :: df         !! degrees of freedom
  real(wp), intent(in), optional :: mu         !! distribution location (~mean)
  real(wp), intent(in), optional :: sigma      !! distribution dispersion/scale (~std. dev.)
  logical , intent(in), optional :: logscale   !! true returns log densities
  real(wp)                       :: mu_w       !! final value of mu
  real(wp)                       :: sigma_w    !! final value of sigma
  logical                        :: logscale_w !! final value of logscale
  real(wp)                       :: fx

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sigma = 1, overwrite if specified
  sigma_w = 1.0_wp
  if (present(sigma)) sigma_w = sigma

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale

  ! check if sigma value is valid
  if (sigma_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

  ! check if degrees of freedom value is valid
  if (df .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

! ---- compute PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_t_logpdf_core(x, df, mu_w, sigma_w)
  else
     fx = f_dst_t_pdf_core(x, df, mu_w, sigma_w)
  endif

end function f_dst_t_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_t_pdf_core(x, df, mu, sigma) result(fx)

! ==== Description
!! Probability density function for student t distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: df      !! degrees of freedom
  real(wp), intent(in) :: mu      !! distribution location (~mean)
  real(wp), intent(in) :: sigma   !! distribution dispersion/scale (~standard deviation)
  real(wp)             :: fx

! ==== Instructions

! ---- compute PDF

  ! calculate probability/fx
  fx = gamma((df + 1.0_wp) / 2.0_wp) / &
     & (sigma * sqrt(df * c_pi) * gamma(df / 2.0_wp)) * &
     & (1.0_wp + ( ( (x - mu) / sigma )**2 ) / df)** &
     & (-(df + 1.0_wp) / 2.0_wp)

end function f_dst_t_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_t_logpdf_core(x, df, mu, sigma) result(lfx)

! ==== Description
!! Log probability density function for student t distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: df      !! degrees of freedom
  real(wp), intent(in) :: mu      !! distribution location (~mean)
  real(wp), intent(in) :: sigma   !! distribution dispersion/scale (~standard deviation)
  real(wp)             :: z       !! z-score
  real(wp)             :: h       !! half of degrees of freedom
  real(wp)             :: lg      !! log(gamma(h + 0.5) / gamma(h))
  real(wp)             :: lfx

! ==== Instructions

! ---- compute log PDF

  ! compute z-score
  z = (x - mu) / sigma

  ! calculate log of gamma ratio
  h = 0.5_wp * df
  if (h .gt. 100.0_wp) then
     ! use asymptotic series only for large h
     ! (avoid cancellation of 2 large log gamma values)
     lg = 0.5_wp * log(h) - 1.0_wp / (8.0_wp * h) &
        & + 1.0_wp / (192.0_wp * h**3) - 1.0_wp / (640.0_wp * h**5)
  else
     lg = log_gamma(h + 0.5_wp) - log_gamma(h)
  endif

  ! calculate log probability/lfx
  lfx = lg - 0.5_wp * log(df * c_pi) - log(sigma) &
      & - 0.5_wp * (df + 1.0_wp) * f_utl_log1p(z * z / df)

end function f_dst_t_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_t_cdf(x, df, mu, sigma, tail) result(p)

! ==== Description
!! Impure wrapper function for `f_dst_t_cdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)        , intent(in)           :: x           !! sample position
  real(wp)        , intent(in)           :: df          !! degrees of freedom
  real(wp)        , intent(in), optional :: mu          !! distribution location (mean)
  real(wp)        , intent(in), optional :: sigma       !! distribution dispersion/scale (standard deviation)
  character(len=*), intent(in), optional :: tail        !! tail options
  real(wp)                               :: mu_w        !! final value of mu
  real(wp)                               :: sigma_w     !! final value of sigma
  character(len=16)                      :: tail_w      !! final tail option
  real(wp)                               :: p           !! returned probability integral

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sigma = 1, overwrite if specified
  sigma_w = 1.0_wp
  if (present(sigma)) sigma_w = sigma

  ! assume left-tailed, overwrite if specified
  tail_w = "left"
  if (present(tail)) tail_w = tail

  ! check if sigma value is valid
  if (sigma_w .le. 0.0_wp) then
     ! write error message and assign NaN value if value invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if tail options are valid
  if (tail_w .ne. "left" .and. tail_w .ne. "right" .and. &
     &tail_w .ne. "two" .and. tail_w .ne. "confidence") then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(2))
     p = f_utl_assign_nan()
     return
  endif

  ! check if degrees of freedom value is valid
  if (df .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

! ---- compute CDF

  ! call pure function to calculate probability integral
  p = f_dst_t_cdf_core(x, df, mu_w, sigma_w, tail_w)

end function f_dst_t_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_t_cdf_core(x, df, mu, sigma, tail) result(p)

! ==== Description
!! Cumulative distribution function for student t distribution.

! ==== Declarations
  real(wp)        , intent(in) :: x           !! sample position
  real(wp)        , intent(in) :: df          !! degrees of freedom
  real(wp)        , intent(in) :: mu          !! distribution location (mean)
  real(wp)        , intent(in) :: sigma       !! distribution dispersion/scale (standard deviation)
  character(len=*), intent(in) :: tail        !! tail options
  real(wp)                     :: z           !! z-score
  real(wp)                     :: xbeta, a, b !! parameters for beta function
  real(wp)                     :: p           !! returned probability integral

! ==== Instructions

! ---- compute CDF

  ! compute z-score
  z = (x - mu) / sigma

  ! shape parameters for beta function
  a = 0.5_wp * df
  b = 0.5_wp
  xbeta = df / (df + z**2)

  ! compute integral (left tailed)
  if (z .ge. 0.0_wp) then
    p = 1.0_wp - 0.5_wp * f_dst_betai_core(xbeta, a, b)
  else
    p = 0.5_wp * f_dst_betai_core(xbeta, a, b)
  endif

  ! tail options
  ! NOTE: alternatively, compare z to 0.0 instead of x to mu
  select case(tail)
    ! left-tailed; P(z<x)
     case("left")
        p = p
     ! right-tailed; P(z>x)
     case("right")
        p = 1.0_wp - p
     ! two-tailed
     case("two")
        if (x .gt. mu) then
           p = 2.0_wp * (1.0_wp - p)
        elseif (x .le. mu) then
           p = 2.0_wp * p
        endif
     ! confidence interval
     case("confidence")
        if (x .gt. mu) then
           p = 1.0_wp - 2.0_wp * (1.0_wp - p)
        elseif (x .le. mu) then
           p = 1.0_wp - 2.0_wp * p
        endif
   end select

end function f_dst_t_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_t_ppf(p, df, mu, sigma) result(x)

! ==== Description
!! Impure wrapper function for `f_dst_t_ppf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)   , intent(in)           :: p       !! probability between 0.0 - 1.0
  real(wp)   , intent(in)           :: df      !! degrees of freedom
  real(wp)   , intent(in), optional :: mu      !! distribution location (mean)
  real(wp)   , intent(in), optional :: sigma   !! distribution dispersion/scale (standard deviation)
  real(wp)                          :: mu_w    !! final value of mu
  real(wp)                          :: sigma_w !! final value of sigma
  real(wp)                          :: x       !! sample position

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sigma = 1, overwrite if specified
  sigma_w = 1.0_wp
  if (present(sigma)) sigma_w = sigma

  ! check if sigma value is valid
  if (sigma_w .le. 0.0_wp) then
     ! write error message and assign NaN value if value invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if degrees of freedom value is valid
  if (df .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if p value is valid
  if (p .gt. 1.0_wp .or. p .lt. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

! ---- compute PPF

  ! call pure function to calculate x
  x = f_dst_t_ppf_core(p, df, mu_w, sigma_w)

  ! issue warning in case of suspicious result
  if (f_utl_is_nan(x)) call s_err_warn(fsml_warning(1))

end function f_dst_t_ppf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_t_ppf_core(p, df, mu, sigma) result(x)

! ==== Description
!! Percent point function/quantile function for t distribution.

! ==== Declarations
  real(wp)   , intent(in) :: p                  !! probability between 0.0 - 1.0
  real(wp)   , intent(in) :: df                 !! degrees of freedom
  real(wp)   , intent(in) :: mu                 !! distribution location (mean)
  real(wp)   , intent(in) :: sigma              !! distribution dispersion/scale (standard deviation)
  integer(i4), parameter  :: i_max = c_bisect_i !! max. number of iterations
  real(wp)   , parameter  :: tol = c_conv_tol   !! p deviation tolerance
  real(wp)                :: a, b               !! section bounds for bisection algorithm
  real(wp)                :: x_mid, p_mid       !! x and p mid points in bisection algorithm
  integer(i4)             :: i                  !! for iteration
  real(wp)                :: x                  !! sample position

! ==== Instructions

! ---- compute PPF

  ! set initial section bounds
  a = -20.0_wp
  b = 20.0_wp

  ! iteratively refine with bisection method
  do i = 1, i_max
     x_mid = 0.5_wp * (a + b)
     ! difference between passed p and new mid point p
     p_mid = f_dst_t_cdf_core(x_mid, df, mu=0.0_wp, sigma=1.0_wp, tail="left") - p
     ! check if difference is acceptable, update section if not
     if (abs(p_mid) .lt. tol) then
        ! pass final x value and adjust for mu and sigma
        x = mu + sigma * x_mid
        return
     elseif (p_mid .lt. 0.0_wp) then
        a = x_mid
     else
        b = x_mid
     endif
  enddo

  ! if x not found in iterations, pass NaN
  if (i .ge. i_max) x = f_utl_assign_nan()

end function f_dst_t_ppf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_gamma_pdf(x, alpha, beta, loc, logscale) result(fx)

! ==== Description
!! Impure wrapper function for `f_dst_gamma_pdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: x          !! sample position
  real(wp), intent(in), optional :: alpha      !! shape  parameter
  real(wp), intent(in), optional :: beta       !! scale parameter
  real(wp), intent(in), optional :: loc        !! location parameter
  logical , intent(in), optional :: logscale   !! true returns log densities
  real(wp)                       :: alpha_w    !! final value for alpha
  real(wp)                       :: beta_w     !! final value for beta
  real(wp)                       :: loc_w      !! final value for loc
  logical                        :: logscale_w !! final value of logscale
  real(wp)                       :: z          !! shifted and scaled variable
  real(wp)                       :: fx

! ==== Instructions

! ---- handle input

  ! assume alpha = 1, overwrite if specified
  alpha_w = 1.0_wp
  if (present(alpha)) alpha_w = alpha

  ! assume beta = 1, overwrite if specified
  beta_w = 1.0_wp
  if (present(beta)) beta_w = beta

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale

  ! check if alpha value is valid
  if (alpha_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

  ! check if beta value is valid
  if (beta_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

! ---- compute PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_gamma_logpdf_core(x, alpha_w, beta_w, loc_w)
  else
     fx = f_dst_gamma_pdf_core(x, alpha_w, beta_w, loc_w)
  endif


end function f_dst_gamma_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_gamma_pdf_core(x, alpha, beta, loc) result(fx)

! ==== Description
!! Probability density function for gamma distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: alpha   !! shape  parameter
  real(wp), intent(in) :: beta    !! scale parameter
  real(wp), intent(in) :: loc     !! location parameter
  real(wp)             :: z       !! shifted and scaled variable
  real(wp)             :: fx

! ==== Instructions

! ---- compute PDF

  ! calculate probability/fx
  if ( x .le. loc) then
     fx = 0.0_wp
  else
     z = (x - loc) / beta
     fx = ( (x - loc) ** (alpha - 1.0_wp) ) * exp( -z ) / &
        & ( beta ** alpha * gamma(alpha) )
  endif

end function f_dst_gamma_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_gamma_logpdf_core(x, alpha, beta, loc) result(lfx)

! ==== Description
!! Log probability density function for gamma distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: alpha   !! shape  parameter
  real(wp), intent(in) :: beta    !! scale parameter
  real(wp), intent(in) :: loc     !! location parameter
  real(wp)             :: z       !! shifted and scaled variable
  real(wp)             :: lfx

! ==== Instructions

! ---- compute log PDF

  ! calculate log probability/lfx
  if (x .le. loc) then
     lfx = f_utl_assign_ninf()
  else
     z   = (x - loc) / beta
     lfx = (alpha - 1.0_wp) * log(z) - z - log_gamma(alpha) - log(beta)
  endif

end function f_dst_gamma_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_gamma_cdf(x, alpha, beta, loc, tail) result(p)

! ==== Description
!! Impure wrapper function for `f_dst_gamma_cdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)        , intent(in)           :: x       !! sample position
  real(wp)        , intent(in), optional :: alpha   !! shape  parameter
  real(wp)        , intent(in), optional :: beta    !! scale parameter
  real(wp)        , intent(in), optional :: loc     !! location parameter
  character(len=*), intent(in), optional :: tail    !! tail options
  real(wp)                               :: alpha_w !! final value for alpha
  real(wp)                               :: beta_w  !! final value for beta
  real(wp)                               :: loc_w   !! final value for loc
  character(len=16)                      :: tail_w  !! final tail option
  real(wp)                               :: z       !! standardised variable
  real(wp)                               :: p       !! returned probability integral

! ==== Instructions

! ---- handle input

  ! assume alpha = 1, overwrite if specified
  alpha_w = 1.0_wp
  if (present(alpha)) alpha_w = alpha

  ! assume beta = 1, overwrite if specified
  beta_w = 1.0_wp
  if (present(beta)) beta_w = beta

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume left-tailed, overwrite if specified
  tail_w = "left"
  if (present(tail)) tail_w = tail

  ! check if alpha value is valid
  if (alpha_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if beta value is valid
  if (beta_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if tail options are valid
  if (tail_w .ne. "left" .and. tail_w .ne. "right" .and. &
     &tail_w .ne. "two" .and. tail_w .ne. "confidence") then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(2))
     p = f_utl_assign_nan()
     return
  endif

! ---- compute CDF

  ! call pure function to calculate probability integral
  p = f_dst_gamma_cdf_core(x, alpha_w, beta_w, loc_w, tail_w)


end function f_dst_gamma_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_gamma_cdf_core(x, alpha, beta, loc, tail) result(p)

! ==== Description
!! Cumulative distribution function for gamma distribution.

! ==== Declarations
  real(wp)        , intent(in) :: x       !! sample position
  real(wp)        , intent(in) :: alpha   !! shape  parameter
  real(wp)        , intent(in) :: beta    !! scale parameter
  real(wp)        , intent(in) :: loc     !! location parameter
  character(len=*), intent(in) :: tail    !! tail options
  real(wp)                     :: z       !! standardised variable
  real(wp)                     :: p       !! returned probability integral

! ==== Instructions

! ---- compute CDF

  ! compute integral (left tailed)
  if (x .le. loc .or. alpha .le. 0.0_wp .or. beta .le. 0.0_wp) then
     p = 0.0_wp
  else
     z = (x - loc) / beta
     p = f_dst_gammai_core(z, alpha)
  endif

  ! tail options
  select case(tail)
    ! left-tailed; P(z<x)
     case("left")
        p = p
     ! right-tailed; P(z>x)
     case("right")
        p = 1.0_wp - p
     ! two-tailed
     case("two")
        p = 2.0_wp * (1.0_wp - p)
     ! confidence interval
     case("confidence")
        p = 1.0_wp - 2.0_wp * (1.0_wp - p)
   end select

end function f_dst_gamma_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_gamma_ppf(p, alpha, beta, loc) result(x)

! ==== Description
!! Impure wrapper function for `f_dst_gamma_ppf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)   , intent(in)           :: p                !! probability between 0.0 - 1.0
  real(wp)   , intent(in), optional :: alpha            !! shape  parameter
  real(wp)   , intent(in), optional :: beta             !! scale parameter
  real(wp)   , intent(in), optional :: loc              !! location parameter
  real(wp)                          :: alpha_w          !! final value for alpha
  real(wp)                          :: beta_w           !! final value for beta
  real(wp)                          :: loc_w            !! final value for loc
  real(wp)                          :: x                !! sample position

! ==== Instructions

! ---- handle input

  ! assume alpha = 1, overwrite if specified
  alpha_w = 1.0_wp
  if (present(alpha)) alpha_w = alpha

  ! assume beta = 1, overwrite if specified
  beta_w = 1.0_wp
  if (present(beta)) beta_w = beta

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! check if alpha value is valid
  if (alpha_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if beta value is valid
  if (beta_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if p value is valid
  if (p .gt. 1.0_wp .or. p .lt. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

! ---- compute PPF

  ! call pure function to calculate x
  x = f_dst_gamma_ppf_core(p, alpha_w, beta_w, loc_w)

  ! issue warning in case of suspicious result
  if (f_utl_is_nan(x)) call s_err_warn(fsml_warning(1))

end function f_dst_gamma_ppf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_gamma_ppf_core(p, alpha, beta, loc) result(x)

! ==== Description
!! Percent point function/quantile function for gamma distribution.

! ==== Declarations
  real(wp)   , intent(in) :: p                  !! probability between 0.0 - 1.0
  real(wp)   , intent(in) :: alpha              !! shape  parameter
  real(wp)   , intent(in) :: beta               !! scale parameter
  real(wp)   , intent(in) :: loc                !! location parameter
  integer(i4), parameter  :: i_max = c_bisect_i !! max. number of iterations
  real(wp)   , parameter  :: tol = c_conv_tol   !! p deviation tolerance
  real(wp)                :: a, b               !! section bounds for bisection algorithm
  real(wp)                :: x_mid, p_mid       !! x and p mid points in bisection algorithm
  integer(i4)             :: i                  !! for iteration
  real(wp)                :: x                  !! sample position

! ==== Instructions

! ---- compute PPF

  ! set initial section
  a = loc
  b = loc + alpha * beta * 10.0_wp

  ! iteratively refine with bisection method
  do i = 1, i_max
     x_mid = 0.5_wp * (a + b)
     ! difference between passed p and new mid point p
     p_mid = f_dst_gamma_cdf_core(x_mid, alpha=alpha&
          &, beta=beta, loc=loc, tail="left") - p
     ! check if difference is acceptable, update section if not
     if (abs(p_mid) .lt. tol) then
        ! pass final x value
        x = x_mid
        return
     elseif (p_mid .lt. 0.0_wp) then
        a = x_mid
     else
        b = x_mid
     endif
  enddo

  ! if x not found in iterations, pass NaN
  if (i .ge. i_max) x = f_utl_assign_nan()

end function f_dst_gamma_ppf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_exp_pdf(x, lambda, loc, logscale) result(fx)

! ==== Description
!! Impure wrapper function for `f_dst_exp_pdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: x          !! sample position
  real(wp), intent(in), optional :: loc        !! location parameter
  real(wp), intent(in), optional :: lambda     !! lambda parameter, beta(scale) = 1/lambda = mu/mean
  logical , intent(in), optional :: logscale   !! true returns log densities
  real(wp)                       :: loc_w      !! final value for loc
  real(wp)                       :: lambda_w   !! final value for lambda
  logical                        :: logscale_w !! final value of logscale
  real(wp)                       :: fx

! ==== Instructions

! ---- handle input

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume lambda = 1, overwrite if specified
  lambda_w = 1.0_wp
  if (present(lambda)) lambda_w = lambda

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale

  ! check if lambda value is valid
  if (lambda_w .le. 0.0_wp) then
     ! write error message and assign NaN value if value invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

! ---- compute PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_exp_logpdf_core(x, lambda_w, loc_w)
  else
     fx = f_dst_exp_pdf_core(x, lambda_w, loc_w)
  endif

end function f_dst_exp_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_exp_pdf_core(x, lambda, loc) result(fx)

! ==== Description
!! Probability density function for exponential distribution.

! ==== Declarations
  real(wp), intent(in) :: x        !! sample position
  real(wp), intent(in) :: loc      !! location parameter
  real(wp), intent(in) :: lambda   !! lambda parameter, beta(scale) = 1/lambda = mu/mean
  real(wp)             :: fx

! ==== Instructions

! ---- compute PDF

  ! calculate probability/fx
  if (x .lt. loc) then
     fx = 0.0_wp
  elseif (lambda .lt. 0.0_wp) then
     fx = 0.0_wp
  else
     fx = lambda * exp( -lambda * (x - loc) )
  endif

end function f_dst_exp_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_exp_logpdf_core(x, lambda, loc) result(lfx)

! ==== Description
!! Log probability density function for exponential distribution.

! ==== Declarations
  real(wp), intent(in) :: x        !! sample position
  real(wp), intent(in) :: loc      !! location parameter
  real(wp), intent(in) :: lambda   !! lambda parameter, beta(scale) = 1/lambda = mu/mean
  real(wp)             :: lfx

! ==== Instructions

! ---- compute log PDF

  ! calculate log probability/lfx
  if (x .lt. loc) then
     lfx = f_utl_assign_ninf()
  elseif (lambda .le. 0.0_wp) then
     lfx = f_utl_assign_ninf()
  else
     lfx = log(lambda) - lambda * (x - loc)
  endif

end function f_dst_exp_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_exp_cdf(x, lambda, loc, tail) result(p)

! ==== Description
!! Impure wrapper function for `f_dst_exp_cdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)        , intent(in)           :: x        !! sample position
  real(wp)        , intent(in), optional :: loc      !! location parameter
  real(wp)        , intent(in), optional :: lambda   !! lambda parameter, beta(scale) = 1/lambda = mu/mean
  character(len=*), intent(in), optional :: tail     !! tail options
  real(wp)                               :: loc_w    !! final value for loc
  real(wp)                               :: lambda_w !! final value for lambda
  character(len=16)                      :: tail_w   !! final tail option
  real(wp)                               :: p        !! returned probability integral

! ==== Instructions

! ---- handle input

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume lambda = 1, overwrite if specified
  lambda_w = 1.0_wp
  if (present(lambda)) lambda_w = lambda

  ! assume left-tailed, overwrite if specified
  tail_w = "left"
  if (present(tail)) tail_w = tail

  ! check if lambda value is valid
  if (lambda_w .le. 0.0_wp) then
     ! write error message and assign NaN value if value invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if tail options are valid
  if (tail_w .ne. "left" .and. tail_w .ne. "right" .and. &
     &tail_w .ne. "two" .and. tail_w .ne. "confidence") then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(2))
     p = f_utl_assign_nan()
     return
  endif

! ---- compute CDF

  ! call pure function to calculate probability integral
  p = f_dst_exp_cdf_core(x, lambda_w, loc_w, tail_w)

end function f_dst_exp_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_exp_cdf_core(x, lambda, loc, tail) result(p)

! ==== Description
!! Cumulative distribution function for exponential distribution.

! ==== Declarations
  real(wp)        , intent(in) :: x        !! sample position
  real(wp)        , intent(in) :: loc      !! location parameter
  real(wp)        , intent(in) :: lambda   !! lambda parameter, beta(scale) = 1/lambda = mu/mean
  character(len=*), intent(in) :: tail     !! tail options
  real(wp)                     :: p        !! returned probability integral

! ==== Instructions

! ---- compute CDF

  ! compute integral (left tailed)
  if (x .lt. loc) then
     p = 0.0_wp
  elseif (lambda .lt. 0.0_wp) then
     p = 0.0_wp
  else
     p = 1.0_wp - exp( - lambda * (x - loc) )
  endif

  ! tail options
  select case(tail)
    ! left-tailed; P(z<x)
     case("left")
        p = p
     ! right-tailed; P(z>x)
     case("right")
        p = 1.0_wp - p
   end select

end function f_dst_exp_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_exp_ppf(p, lambda, loc) result(x)

! ==== Description
!! Impure wrapper function for `f_dst_exp_ppf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)   , intent(in)           :: p        !! probability between 0.0 - 1.0
  real(wp)   , intent(in), optional :: loc      !! location parameter
  real(wp)   , intent(in), optional :: lambda   !! lambda parameter, beta(scale) = 1/lambda = mu/mean
  real(wp)                          :: loc_w    !! final value for loc
  real(wp)                          :: lambda_w !! final value for lambda
  real(wp)                          :: x        !! sample position

! ==== Instructions

! ---- handle input

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume lambda = 1, overwrite if specified
  lambda_w = 1.0_wp
  if (present(lambda)) lambda_w = lambda

  ! check if lambda value is valid
  if (lambda_w .le. 0.0_wp) then
     ! write error message and assign NaN value if value invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if p value is valid
  if (p .gt. 1.0_wp .or. p .lt. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

! ---- compute PPF

  ! call pure function to calculate x
  x = f_dst_exp_ppf_core(p, lambda_w, loc_w)

  ! issue warning in case of suspicious result
  if (f_utl_is_nan(x)) call s_err_warn(fsml_warning(1))

end function f_dst_exp_ppf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_exp_ppf_core(p, lambda, loc) result(x)

! ==== Description
!! Percent point function/quantile function for exponential distribution.

! ==== Declarations
  real(wp)   , intent(in) :: p                  !! probability between 0.0 - 1.0
  real(wp)   , intent(in) :: loc                !! location parameter
  real(wp)   , intent(in) :: lambda             !! lambda parameter, beta(scale) = 1/lambda = mu/mean
  integer(i4), parameter  :: i_max = c_bisect_i !! max. number of iterations
  real(wp)   , parameter  :: tol = c_conv_tol   !! p deviation tolerance
  real(wp)                :: a, b               !! section bounds for bisection algorithm
  real(wp)                :: x_mid, p_mid       !! x and p mid points in bisection algorithm
  integer(i4)             :: i                  !! for iteration
  real(wp)                :: x                  !! sample position

! ==== Instructions

! ---- compute PPF

  ! set initial section (min possible approaches 0)
  a = loc
  b = loc - log(1.0_wp - p) / lambda * 10.0_wp

  ! iteratively refine with bisection method
  do i = 1, i_max
     x_mid = 0.5_wp * (a + b)
     ! difference between passed p and new mid point p
     p_mid = f_dst_exp_cdf_core(x_mid, lambda=lambda, loc=loc, tail="left") - p
     ! check if difference is acceptable, update section if not
     if (abs(p_mid) .lt. tol) then
        ! pass final x value
        x = x_mid
        return
     elseif (p_mid .lt. 0.0_wp) then
        a = x_mid
     else
        b = x_mid
     endif
  enddo

  ! if x not found in iterations, pass NaN
  if (i .ge. i_max) x = f_utl_assign_nan()

end function f_dst_exp_ppf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_chi2_pdf(x, df, loc, scale, logscale) result(fx)

! ==== Description
!! Impure wrapper function for `f_dst_chi2_pdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: x          !! sample position
  real(wp), intent(in)           :: df         !! degrees of freedom
  real(wp), intent(in), optional :: loc        !! location parameter
  real(wp), intent(in), optional :: scale      !! scale parameter
  logical , intent(in), optional :: logscale   !! true returns log densities
  real(wp)                       :: loc_w      !!  final value for loc
  real(wp)                       :: scale_w    !! final value for scale
  logical                        :: logscale_w !! final value of logscale
  real(wp)                       :: fx         !! resulting PDF value

! ==== Instructions

! ---- handle input

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume scale = 1, overwrite if specified
  scale_w = 1.0_wp
  if (present(scale)) scale_w = scale

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale

  ! check if scale value is valid
  if (scale_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

  ! check if degrees of freedom value is valid
  if (df .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

! ----compute PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_chi2_logpdf_core(x, df, loc_w, scale_w)
  else
     fx = f_dst_chi2_pdf_core(x, df, loc_w, scale_w)
  endif

end function f_dst_chi2_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_chi2_pdf_core(x, df, loc, scale) result(fx)

! ==== Description
!! Probability density function for the chi-squared distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: df      !! degrees of freedom
  real(wp), intent(in) :: loc     !! location parameter
  real(wp), intent(in) :: scale   !! scale parameter
  real(wp)             :: z       !! standardised variable
  real(wp)             :: fx      !! resulting PDF value

! ==== Instructions

! ----compute PDF
  z = (x - loc) / scale
  if (z .le. 0.0_wp .or. df .le. 0.0_wp .or. scale .le. 0.0_wp) then
     fx = 0.0_wp
  else
     fx = (1.0_wp / (2.0_wp ** (df / 2.0_wp) * &
        & gamma(df / 2.0_wp) * scale)) * &
        & z ** (df / 2.0_wp - 1.0_wp) * exp(-z / 2.0_wp)
  endif

end function f_dst_chi2_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_chi2_logpdf_core(x, df, loc, scale) result(lfx)

! ==== Description
!! Log probability density function for the chi-squared distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: df      !! degrees of freedom
  real(wp), intent(in) :: loc     !! location parameter
  real(wp), intent(in) :: scale   !! scale parameter
  real(wp)             :: z       !! standardised variable
  real(wp)             :: lfx     !! resulting log PDF value

! ==== Instructions

! ---- compute log PDF
  z = (x - loc) / scale
  if (z .le. 0.0_wp .or. df .le. 0.0_wp .or. scale .le. 0.0_wp) then
     lfx = f_utl_assign_ninf()
  else
     lfx = (0.5_wp * df - 1.0_wp) * log(z) - 0.5_wp * z &
         & - 0.5_wp * df * log(2.0_wp) - log_gamma(0.5_wp * df) &
         & - log(scale)
  endif

end function f_dst_chi2_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_chi2_cdf(x, df, loc, scale, tail) result(p)

! ==== Description
!! Impure wrapper function for `f_dst_chi2_cdf_core`.
!! Handles optional arguments and invalid values for arguments.

  ! ==== Declarations
  real(wp)        , intent(in)           :: x       !! sample position
  real(wp)        , intent(in)           :: df      !! degrees of freedom
  real(wp)        , intent(in), optional :: loc     !! location parameter
  real(wp)        , intent(in), optional :: scale   !! scale parameter
  character(len=*), intent(in), optional :: tail    !! tail options
  real(wp)                               :: loc_w   !! final value for loc
  real(wp)                               :: scale_w !! final value for scale
  character(len=16)                      :: tail_w  !! final tail option
  real(wp)                               :: p       !! resulting CDF value

! ==== Instructions

! ---- handle input

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume scale = 1, overwrite if specified
  scale_w = 1.0_wp
  if (present(scale)) scale_w = scale

  ! assume left-tailed, overwrite if specified
  tail_w = "left"
  if (present(tail)) tail_w = tail

  ! check if scale value is valid
  if (scale_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if degrees of freedom value is valid
  if (df .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if tail options are valid
  if (tail_w .ne. "left" .and. tail_w .ne. "right" .and. &
     &tail_w .ne. "two" .and. tail_w .ne. "confidence") then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(2))
     p = f_utl_assign_nan()
     return
  endif

! ----compute CDF

  ! call pure function to calculate probability integral
  p = f_dst_chi2_cdf_core(x, df, loc_w, scale_w, tail_w)

end function f_dst_chi2_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_chi2_cdf_core(x, df, loc, scale, tail) result(p)

! ==== Description
!! Cumulative distribution function for the chi-squared distribution.

  ! ==== Declarations
  real(wp)        , intent(in) :: x       !! sample position
  real(wp)        , intent(in) :: df      !! degrees of freedom
  real(wp)        , intent(in) :: loc     !! location parameter
  real(wp)        , intent(in) :: scale   !! scale parameter
  character(len=*), intent(in) :: tail    !! tail options
  real(wp)                     :: z       !! standardised variable
  real(wp)                     :: p       !! resulting CDF value

! ==== Instructions

! ----compute CDF

  ! compute integral (left tailed)
  z = (x - loc) / scale
  if (z .le. 0.0_wp .or. df .le. 0.0_wp .or. scale .le. 0.0_wp) then
     p = 0.0_wp
  else
     p = f_dst_gammai_core(z / 2.0_wp, df / 2.0_wp)
  endif

  ! tail options
  select case(tail)
    ! left-tailed; P(z<x)
     case("left")
        p = p
     ! right-tailed; P(z>x)
     case("right")
        p = 1.0_wp - p
     ! two-tailed
     case("two")
        if (x .gt. loc) then
           p = 2.0_wp * (1.0_wp - p)
        elseif (x .le. loc) then
           p = 2.0_wp * p
        endif
     ! confidence interval
     case("confidence")
        if (x .gt. loc) then
           p = 1.0_wp - 2.0_wp * (1.0_wp - p)
        elseif (x .le. loc) then
           p = 1.0_wp - 2.0_wp * p
        endif
   end select

end function f_dst_chi2_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_chi2_ppf(p, df, loc, scale) result(x)

! ==== Description
!! Impure wrapper function for `f_dst_chi2_ppf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: p                !! probability between 0.0 and 1.0
  real(wp), intent(in)           :: df               !! degrees of freedom
  real(wp), intent(in), optional :: loc              !! location parameter
  real(wp), intent(in), optional :: scale            !! scale parameter
  real(wp)                       :: loc_w            !! final value for loc
  real(wp)                       :: scale_w          !! final value for scale
  real(wp)                       :: x                !! sample position

! ==== Instructions

! ---- handle input

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume scale = 1, overwrite if specified
  scale_w = 1.0_wp
  if (present(scale)) scale_w = scale

  ! check if scale value is valid
  if (scale_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if degrees of freedom value is valid
  if (df .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if p value is valid
  if (p .gt. 1.0_wp .or. p .lt. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

! ---- compute PPF

  ! call pure function to calculate x
  x = f_dst_chi2_ppf_core(p, df, loc_w, scale_w)

  ! issue warning in case of suspicious result
  if (f_utl_is_nan(x)) call s_err_warn(fsml_warning(1))

end function f_dst_chi2_ppf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_chi2_ppf_core(p, df, loc, scale) result(x)

! ==== Description
!! Percent point function/quantile function for the chi-squared distribution.

! ==== Declarations
  real(wp), intent(in)   :: p                  !! probability between 0.0 and 1.0
  real(wp), intent(in)   :: df                 !! degrees of freedom
  real(wp), intent(in)   :: loc                !! location parameter
  real(wp), intent(in)   :: scale              !! scale parameter
  integer(i4), parameter :: i_max = c_bisect_i !! max. number of iterations
  real(wp)   , parameter :: tol = c_conv_tol   !! tolerance for convergence
  real(wp)               :: a, b               !! interval bounds
  real(wp)               :: x_mid, p_mid       !! midpoint and corresponding CDF value
  integer(i4)            :: i                  !! iteration counter
  real(wp)               :: x                  !! sample position

! ==== Instructions

! ---- compute PPF

  ! set initial section (min possible approaches 0)
  a = loc
  b = loc + df * 10.0_wp

  ! iteratively refine with bisection method
  do i = 1, i_max
     x_mid = 0.5_wp * (a + b)
     p_mid = f_dst_chi2_cdf_core(x_mid, df, loc=loc&
          &, scale=scale, tail="left") - p
     if (abs(p_mid) .lt. tol) then
        x = x_mid
        return
     else if (p_mid .lt. 0.0_wp) then
        a = x_mid
     else
        b = x_mid
     end if
  end do

  ! if x not found in iterations, pass NaN
  if (i .ge. i_max) x = f_utl_assign_nan()

end function f_dst_chi2_ppf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_f_pdf(x, d1, d2, loc, scale, logscale) result(fx)

! ==== Description
!! Impure wrapper function for `f_dst_f_pdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: x          !! sample position
  real(wp), intent(in)           :: d1         !! numerator degrees of freedom
  real(wp), intent(in)           :: d2         !! denominator degrees of freedom
  real(wp), intent(in), optional :: loc        !! location parameter
  real(wp), intent(in), optional :: scale      !! scale parameter
  logical , intent(in), optional :: logscale   !! true returns log densities
  real(wp)                       :: loc_w      !! final location
  real(wp)                       :: scale_w    !! final scale
  logical                        :: logscale_w !! final value of logscale
  real(wp)                       :: fx

! ==== Instructions

! ---- handle input

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume scale = 1, overwrite if specified
  scale_w = 1.0_wp
  if (present(scale)) scale_w = scale

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale

  ! check if scale value is valid
  if (scale_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

  ! check if numerator degrees of freedom value is valid
  if (d1 .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

  ! check if denominator degrees of freedom value is valid
  if (d2 .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

! ----compute PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_f_logpdf_core(x, d1, d2, loc_w, scale_w)
  else
     fx = f_dst_f_pdf_core(x, d1, d2, loc_w, scale_w)
  endif

end function f_dst_f_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_f_pdf_core(x, d1, d2, loc, scale) result(fx)

! ==== Description
!! Probability density function for the F distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: d1      !! numerator degrees of freedom
  real(wp), intent(in) :: d2      !! denominator degrees of freedom
  real(wp), intent(in) :: loc     !! location parameter
  real(wp), intent(in) :: scale   !! scale parameter
  real(wp)             :: b       !! beta(0.5*d1, 0.5*d2)
  real(wp)             :: z       !! standardised variable
  real(wp)             :: fx

! ==== Instructions

! ---- compute PDF

  ! get z score (standardise)
  z = (x - loc) / scale

  ! calculate beta(0.5*d1, 0.5*d2) from gamma functions
  B = gamma(0.5_wp * d1) * gamma(0.5_wp * d2) / &
    & gamma(0.5_wp * d1 + 0.5_wp * d2)

  ! calculate probability/fx
  if (z .le. 0.0_wp) then
     fx = 0.0_wp
  else
     fx = sqrt(( (d1 * z) ** d1 * d2 ** d2 ) / &
       & ( (d1 * z + d2)**(d1 + d2) )) / z / (scale * b)
  endif

end function f_dst_f_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_f_logpdf_core(x, d1, d2, loc, scale) result(lfx)

! ==== Description
!! Log probability density function for the F distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: d1      !! numerator degrees of freedom
  real(wp), intent(in) :: d2      !! denominator degrees of freedom
  real(wp), intent(in) :: loc     !! location parameter
  real(wp), intent(in) :: scale   !! scale parameter
  real(wp)             :: lb      !! log(beta(0.5*d1, 0.5*d2))
  real(wp)             :: z       !! standardised variable
  real(wp)             :: lfx

! ==== Instructions

! ---- compute log PDF

  ! get z score (standardise)
  z = (x - loc) / scale

  ! calculate log(beta(0.5*d1, 0.5*d2)) from log gamma functions
  lb = log_gamma(0.5_wp * d1) + log_gamma(0.5_wp * d2) - &
     & log_gamma(0.5_wp * d1 + 0.5_wp * d2)

  ! calculate log probability/lfx
  if (z .le. 0.0_wp) then
     lfx = f_utl_assign_ninf()
  else
     lfx = 0.5_wp * (d1 * log(d1 * z) + d2 * log(d2) - &
         & (d1 + d2) * log(d1 * z + d2)) - log(z) - log(scale) - lb
  endif

end function f_dst_f_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_f_cdf(x, d1, d2, loc, scale, tail) result(p)

! ==== Description
!! Impure wrapper function for `f_dst_f_cdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)        , intent(in)           :: x       !! sample position
  real(wp)        , intent(in)           :: d1      !! numerator degrees of freedom
  real(wp)        , intent(in)           :: d2      !! denominator degrees of freedom
  real(wp)        , intent(in), optional :: loc     !! location parameter
  real(wp)        , intent(in), optional :: scale   !! scale parameter
  character(len=*), intent(in), optional :: tail    !! tail option
  real(wp)                               :: loc_w   !! final location
  real(wp)                               :: scale_w !! final scale
  character(len=16)                      :: tail_w  !! tail option final
  real(wp)                               :: p       !! output probability

! ==== Instructions

! ---- handle input

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume scale = 1, overwrite if specified
  scale_w = 1.0_wp
  if (present(scale)) scale_w = scale

  ! assume left-tailed, overwrite if specified
  tail_w = "left"
  if (present(tail)) tail_w = tail

  ! check if scale value is valid
  if (scale_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if numerator degrees of freedom value is valid
  if (d1 .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if denominator degrees of freedom value is valid
  if (d2 .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if tail options are valid
  if (tail_w .ne. "left" .and. tail_w .ne. "right" .and. &
     &tail_w .ne. "two" .and. tail_w .ne. "confidence") then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(2))
     p = f_utl_assign_nan()
     return
  endif

! ---- compute CDF

  ! call pure function to calculate probability integral
  p = f_dst_f_cdf_core(x, d1, d2, loc_w, scale_w, tail_w)


end function f_dst_f_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_f_cdf_core(x, d1, d2, loc, scale, tail) result(p)

! ==== Description
!! Cumulative density function for the F distribution.

! ==== Declarations
  real(wp)        , intent(in) :: x       !! sample position
  real(wp)        , intent(in) :: d1      !! numerator degrees of freedom
  real(wp)        , intent(in) :: d2      !! denominator degrees of freedom
  real(wp)        , intent(in) :: loc     !! location parameter
  real(wp)        , intent(in) :: scale   !! scale parameter
  character(len=*), intent(in) :: tail    !! tail option
  real(wp)                     :: z       !! standardised variable
  real(wp)                     :: xbeta   !! beta variable
  real(wp)                     :: p       !! output probability

! ==== Instructions

! ---- compute CDF

  ! get z score (standardise)
  z = (x - loc) / scale

  ! z must be positive non-zero; return 0 if not
  if (z .le. 0.0_wp) then
    p = 0.0_wp
    return
  endif

  ! transform to beta domain
  xbeta = (d1 * z) / (d1 * z + d2)
  p = f_dst_betai_core(xbeta, 0.5_wp * d1, 0.5_wp * d2)

  ! tail options
  select case(tail)
    ! left-tailed; P(z<x)
     case("left")
        p = p
     ! right-tailed; P(z>x)
     case("right")
        p = 1.0_wp - p
     ! two-tailed
     case("two")
        if (z .lt. 1.0_wp) then
           p = 2.0_wp * p
        else
           p = 2.0_wp * (1.0_wp - p)
        endif
     ! confidence interval
     case("confidence")
        if (z .lt. 1.0_wp) then
           p = 1.0_wp - 2.0_wp * p
        else
           p = 1.0_wp - 2.0_wp * (1.0_wp - p)
        endif
  end select

end function f_dst_f_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_f_ppf(p, d1, d2, loc, scale) result(x)

! ==== Description
!! Impure wrapper function for `f_dst_f_ppf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: p                !! probability (0.0 < p < 1.0)
  real(wp), intent(in)           :: d1               !! numerator degrees of freedom
  real(wp), intent(in)           :: d2               !! denominator degrees of freedom
  real(wp), intent(in), optional :: loc              !! location parameter
  real(wp), intent(in), optional :: scale            !! scale parameter
  real(wp)                       :: loc_w            !! effective location
  real(wp)                       :: scale_w          !! effective scale
  real(wp)                       :: x                !! result: quantile at p

! ==== Instructions

! ---- handle input

  ! assume loc = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume scale = 1, overwrite if specified
  scale_w = 1.0_wp
  if (present(scale)) scale_w = scale

  ! check if scale value is valid
  if (scale_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if numerator degrees of freedom value is valid
  if (d1 .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if denominator degrees of freedom value is valid
  if (d2 .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if p value is valid
  if (p .gt. 1.0_wp .or. p .lt. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

! ---- compute PPF

  ! call pure function to calculate x
  x = f_dst_f_ppf_core(p, d1, d2, loc_w, scale_w)

  ! issue warning in case of suspicious result
  if (f_utl_is_nan(x)) call s_err_warn(fsml_warning(1))

end function f_dst_f_ppf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_f_ppf_core(p, d1, d2, loc, scale) result(x)

! ==== Description
!! Percent point function / quantile function for the F distribution.

! ==== Declarations
  real(wp), intent(in)   :: p                  !! probability (0.0 < p < 1.0)
  real(wp), intent(in)   :: d1                 !! numerator degrees of freedom
  real(wp), intent(in)   :: d2                 !! denominator degrees of freedom
  real(wp), intent(in)   :: loc                !! location parameter
  real(wp), intent(in)   :: scale              !! scale parameter
  integer(i4), parameter :: i_max = c_bisect_i !! max. number of iterations
  real(wp)   , parameter :: tol = c_conv_tol   !! tolerance for convergence
  real(wp)               :: a, b               !! search bounds
  real(wp)               :: x_mid, p_mid       !! midpoint and its CDF
  integer(i4)            :: i                  !! iteration counter
  real(wp)               :: x                  !! result: quantile at p

! ==== Instructions

! ---- compute PPF

  ! set initial section
  a = loc
  b = loc + scale * 100.0_wp  ! heuristically large upper bound

  ! iteratively refine with bisection method
  do i = 1, i_max
     x_mid = 0.5_wp * (a + b)
     p_mid = f_dst_f_cdf_core(x_mid, d1, d2&
          &, loc=loc, scale=scale, tail="left") - p
     if (abs(p_mid) .lt. tol) then
        x = x_mid
        return
     else if (p_mid .lt. 0.0_wp) then
        a = x_mid
     else
        b = x_mid
     end if
  end do

  ! if x not found in iterations, pass NaN
  if (i .ge. i_max) x = f_utl_assign_nan()

end function f_dst_f_ppf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_gpd_pdf(x, xi, mu, sigma, logscale) result(fx)

! ==== Description
!! Impure wrapper function for `f_dst_gpd_pdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: x          !! sample position
  real(wp), intent(in)           :: xi         !! distribution shape parameter
  real(wp), intent(in), optional :: mu         !! distribution location
  real(wp), intent(in), optional :: sigma      !! distribution dispersion/scale (must be positive)
  logical , intent(in), optional :: logscale   !! true returns log densities
  real(wp)                       :: mu_w       !! final value of mu
  real(wp)                       :: sigma_w    !! final value of sigma
  logical                        :: logscale_w !! final value of logscale
  real(wp)                       :: fx

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sigma = 1, overwrite if specified
  sigma_w = 1.0_wp
  if (present(sigma)) sigma_w = sigma

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale

  ! check if sigma value is valid
  if (sigma_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

! ---- compute PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_gpd_logpdf_core(x, xi, mu_w, sigma_w)
  else
     fx = f_dst_gpd_pdf_core(x, xi, mu_w, sigma_w)
  endif

end function f_dst_gpd_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_gpd_pdf_core(x, xi, mu, sigma) result(fx)

! ==== Description
!! Probability density function for generalised pareto distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: xi      !! distribution shape parameter
  real(wp), intent(in) :: mu      !! distribution location
  real(wp), intent(in) :: sigma   !! distribution dispersion/scale (must be positive)
  real(wp)             :: z       !! z-score
  real(wp)             :: fx

! ==== Instructions

! ---- compute PDF

  ! compute z-score
  z = (x - mu) / sigma

  ! calculate probability/fx
  if (xi .eq. 0.0_wp) then
     if (z .lt. 0.0_wp) then
        fx = 0.0_wp
     else
        fx = exp(-z) / sigma
     endif
  else
     if (z .lt. 0.0_wp .or. &
     &  (xi .lt. 0.0_wp .and. z .gt. -1.0_wp / xi)) then
        fx = 0.0_wp
     else
        fx = (1.0_wp + xi * z) ** (-1.0_wp / xi - 1.0_wp) / sigma
     endif
  endif

end function f_dst_gpd_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_gpd_logpdf_core(x, xi, mu, sigma) result(lfx)

! ==== Description
!! Log probability density function for generalised pareto distribution.

! ==== Declarations
  real(wp), intent(in) :: x       !! sample position
  real(wp), intent(in) :: xi      !! distribution shape parameter
  real(wp), intent(in) :: mu      !! distribution location
  real(wp), intent(in) :: sigma   !! distribution dispersion/scale (must be positive)
  real(wp)             :: z       !! z-score
  real(wp)             :: lfx

! ==== Instructions

! ---- compute log PDF

  ! compute z-score
  z = (x - mu) / sigma

  ! calculate log probability/lfx
  if (xi .eq. 0.0_wp) then
     if (z .lt. 0.0_wp) then
        lfx = f_utl_assign_ninf()
     else
        lfx = -z - log(sigma)
     endif
  else
     if (z .lt. 0.0_wp .or. &
     &  (xi .lt. 0.0_wp .and. z .gt. -1.0_wp / xi)) then
        lfx = f_utl_assign_ninf()
     else
        lfx = -(1.0_wp / xi + 1.0_wp) * f_utl_log1p(xi * z) - log(sigma)
     endif
  endif

end function f_dst_gpd_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_gpd_cdf(x, xi, mu, sigma, tail) result(p)

! ==== Description
!! Impure wrapper function for `f_dst_gpd_cdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)        , intent(in)           :: x       !! sample position
  real(wp)        , intent(in)           :: xi      !! distribution shape parameter
  real(wp)        , intent(in), optional :: mu      !! distribution location
  real(wp)        , intent(in), optional :: sigma   !! distribution dispersion/scale (must be positive)
  character(len=*), intent(in), optional :: tail    !! tail options
  real(wp)                               :: mu_w    !! final value of mu
  real(wp)                               :: sigma_w !! final value of sigma
  character(len=16)                      :: tail_w  !! final tail option
  real(wp)                               :: p       !! returned probability integral

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sigma = 1, overwrite if specified
  sigma_w = 1.0_wp
  if (present(sigma)) sigma_w = sigma

  ! assume left-tailed, overwrite if specified
  tail_w = "left"
  if (present(tail)) tail_w = tail

  ! check if sigma value is valid
  if (sigma_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if tail options are valid
  if (tail_w .ne. "left" .and. tail_w .ne. "right" .and. &
     &tail_w .ne. "two" .and. tail_w .ne. "confidence") then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(2))
     p = f_utl_assign_nan()
     return
  endif

! ---- compute CDF

  ! call pure function to calculate probability integral
  p = f_dst_gpd_cdf_core(x, xi, mu_w, sigma_w, tail_w)


end function f_dst_gpd_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_gpd_cdf_core(x, xi, mu, sigma, tail) result(p)

! ==== Description
!! Cumulative distribution function for generalised pareto distribution.

! ==== Declarations
  real(wp)        , intent(in) :: x       !! sample position
  real(wp)        , intent(in) :: xi      !! distribution shape parameter
  real(wp)        , intent(in) :: mu      !! distribution location
  real(wp)        , intent(in) :: sigma   !! distribution dispersion/scale (must be positive)
  character(len=*), intent(in) :: tail    !! tail options
  real(wp)                     :: z       !! z-score
  real(wp)                     :: p       !! returned probability integral

! ==== Instructions

! ---- compute CDF

  ! compute z-score
  z = (x - mu) / sigma

  ! compute integral (left tailed)
  if (xi .eq. 0.0_wp) then
     if (z .lt. 0.0_wp) then
        p = 0.0_wp
     else
        p = 1.0_wp - exp(-z)
     end if
  else
     if (z .lt. 0.0_wp .or. &
     &  (xi .lt. 0.0_wp .and. z .gt. -1.0_wp / xi)) then
        p = 0.0_wp
     else
        p = 1.0_wp - (1.0_wp + xi * z) ** (-1.0_wp / xi)
     endif
  endif

  ! tail options
  select case(tail)
    ! left-tailed; P(z<x)
     case("left")
        p = p
     ! right-tailed; P(z>x)
     case("right")
        p = 1.0_wp - p
   end select

end function f_dst_gpd_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_gpd_ppf(p, xi, mu, sigma) result(x)

! ==== Description
!! Impure wrapper function for `f_dst_gpd_ppf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)        , intent(in)           :: p       !! probability between 0.0 - 1.0
  real(wp)        , intent(in), optional :: mu      !! distribution location
  real(wp)        , intent(in), optional :: sigma   !! distribution dispersion/scale (must be positive)
  real(wp)        , intent(in), optional :: xi      !! distribution shape parameter
  real(wp)                               :: mu_w    !! final value of mu
  real(wp)                               :: sigma_w !! final value of sigma
  real(wp)                               :: x       !! sample position

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sigma = 1, overwrite if specified
  sigma_w = 1.0_wp
  if (present(sigma)) sigma_w = sigma

  ! check if sigma value is valid
  if (sigma_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if p value is valid
  if (p .gt. 1.0_wp .or. p .lt. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

! ---- compute PPF

  ! call pure function to calculate x
  x = f_dst_gpd_ppf_core(p, xi, mu_w, sigma_w)

end function f_dst_gpd_ppf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_gpd_ppf_core(p, xi, mu, sigma) result(x)

! ==== Description
!! Percent point function/quantile function for generalised pareto distribution.

! ==== Declarations
  real(wp)        , intent(in) :: p       !! probability between 0.0 - 1.0
  real(wp)        , intent(in) :: mu      !! distribution location
  real(wp)        , intent(in) :: sigma   !! distribution dispersion/scale (must be positive)
  real(wp)        , intent(in) :: xi      !! distribution shape parameter
  real(wp)                     :: x       !! sample position

! ==== Instructions

! ---- compute PPF

  ! compute inverse cdf based on xi
  if (abs(xi) .lt. 1.0e-12_wp) then
     ! if xi is approximately zero, use exponential distribution
     x = mu - sigma * log(1.0_wp - p)
  else
     ! if xi is not zero, use general formula
     x = mu + (sigma / xi) * ( (1.0_wp - p) ** (-xi) - 1.0_wp )
  endif

end function f_dst_gpd_ppf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_logistic_pdf(x, mu, scale, logscale) result(fx)

! ==== Description
!! Impure wrapper function for `f_dst_logistic_pdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: x          !! sample position
  real(wp), intent(in), optional :: mu         !! distribution location
  real(wp), intent(in), optional :: scale      !! distribution scale
  logical , intent(in), optional :: logscale   !! true returns log densities
  real(wp)                       :: mu_w       !! final value for mu
  real(wp)                       :: scale_w    !! final value for scale
  logical                        :: logscale_w !! final value of logscale
  real(wp)                       :: fx

! ==== Instructions

! ---- handle input

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sscale = 1, overwrite if specified
  scale_w = 1.0_wp
  if (present(scale)) scale_w = scale

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale

  ! check if scale value is valid
  if (scale_w .le. 0.0_wp) then
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

! ---- compute PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_logistic_logpdf_core(x, mu_w, scale_w)
  else
     fx = f_dst_logistic_pdf_core(x, mu_w, scale_w)
  endif

end function f_dst_logistic_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_logistic_pdf_core(x, mu, scale) result(fx)

! ==== Description
!! Probability density function for logistic distribution.

! ==== Declarations
  real(wp), intent(in) :: x     !! sample position
  real(wp), intent(in) :: mu    !! distribution location
  real(wp), intent(in) :: scale !! distribution scale
  real(wp)             :: z     !! z-score
  real(wp)             :: p     !! probability from CDF
  real(wp)             :: fx

! ==== Instructions

  ! compute z-score
  z  = (x - mu) / scale

  ! CDF evaluation
  if (z .ge. 0.0_wp) then
     p = 1.0_wp / (1.0_wp + exp(-z))
  else
     p = exp(z) / (1.0_wp + exp(z))
  endif

  ! calculate probability/fx
  fx = (p * (1.0_wp - p)) / scale

  ! NOTE: mathematically more intuitive, but less stable:
  ! ez = exp(-z)
  ! fx = ez / (scale * (1.0_wp + ez)**2)

end function f_dst_logistic_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_logistic_logpdf_core(x, mu, scale) result(lfx)

! ==== Description
!! Log probability density function for logistic distribution.

! ==== Declarations
  real(wp), intent(in) :: x     !! sample position
  real(wp), intent(in) :: mu    !! distribution location
  real(wp), intent(in) :: scale !! distribution scale
  real(wp)             :: z     !! absolute z-score (density is symmetric)
  real(wp)             :: lfx

! ==== Instructions

  ! compute absolute z-score
  z = abs((x - mu) / scale)

  ! calculate log probability/lfx
  lfx = -z - 2.0_wp * f_utl_log1p(exp(-z)) - log(scale)

end function f_dst_logistic_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_logistic_cdf(x, mu, scale, tail) result(p)

! ==== Description
!! Impure wrapper function for `f_dst_logistic_cdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)        , intent(in)           :: x       !! sample position
  real(wp)        , intent(in), optional :: mu      !! distribution location
  real(wp)        , intent(in), optional :: scale   !! distribution scale
  character(len=*), intent(in), optional :: tail    !! tail options
  real(wp)                               :: mu_w    !! final value of mu
  real(wp)                               :: scale_w !! final value of scale
  character(len=16)                      :: tail_w  !! final tail option
  real(wp)                               :: p

! ==== Instructions

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume sscale = 1, overwrite if specified
  scale_w = 1.0_wp
  if (present(scale)) scale_w = scale

  ! assume left-tailed, overwrite if specified
  tail_w = "left"
  if (present(tail)) tail_w = tail

  ! check if scale value is valid
  if (scale_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if tail options are valid
  if (tail_w .ne. "left" .and. tail_w .ne. "right" .and. &
     &tail_w .ne. "two"  .and. tail_w .ne. "confidence") then
     call s_err_print(fsml_error(2))
     p = f_utl_assign_nan()
     return
  endif

! ---- compute CDF

  ! call pure function to calculate probability integral
  p = f_dst_logistic_cdf_core(x, mu_w, scale_w, tail_w)

end function f_dst_logistic_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_logistic_cdf_core(x, mu, scale, tail) result(p)

! ==== Description
!! Cumulative distribution function for logistic distribution.

! ==== Declarations
  real(wp)        , intent(in) :: x     !! sample position
  real(wp)        , intent(in) :: mu    !! distribution location
  real(wp)        , intent(in) :: scale !! distribution scale
  character(len=*), intent(in) :: tail  !! tail options
  real(wp)                     :: z     !! z-score
  real(wp)                     :: p

! ==== Instructions

  ! compute z-score
  z = (x - mu) / scale

  ! compute integral (left tailed); partition by z for numerical stability
  if (z .ge. 0.0_wp) then
     p = 1.0_wp / (1.0_wp + exp(-z))
  else
     p = exp(z) / (1.0_wp + exp(z))
  endif

  ! tail options
  select case(tail)
    ! left-tailed; P(z<x)
     case("left")
        p = p
     ! right-tailed; P(z>x)
     case("right")
        p = 1.0_wp - p
     ! two-tailed
     case("two")
        if (x .gt. mu) then
           p = 2.0_wp * (1.0_wp - p)
        else
           p = 2.0_wp * p
        endif
     ! confidence interval
     case("confidence")
        if (x .gt. mu) then
           p = 1.0_wp - 2.0_wp * (1.0_wp - p)
        else
           p = 1.0_wp - 2.0_wp * p
        endif
  end select

end function f_dst_logistic_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_logistic_ppf(p, mu, scale) result(x)

! ==== Description
!! Impure wrapper function for `f_dst_logistic_ppf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: p       !! probability between 0.0 - 1.0
  real(wp), intent(in), optional :: mu      !! distribution location (mean)
  real(wp), intent(in), optional :: scale   !! distribution scale
  real(wp)                       :: p_w     !! final value of p
  real(wp)                       :: mu_w    !! final value of mu
  real(wp)                       :: scale_w !! final value of scale
  real(wp)                       :: x

! ==== Instructions

  ! assume location/mean = 0, overwrite if specified
  mu_w = 0.0_wp
  if (present(mu)) mu_w = mu

  ! assume scale = 1, overwrite if specified
  scale_w = 1.0_wp
  if (present(scale)) scale_w = scale

  ! check if scale value is valid
  if (scale_w .le. 0.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if p value is valid
  if (p .le. 0.0_wp .or. p .ge. 1.0_wp) then
     ! write error message and assign NaN value if invalid
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

! ---- compute PPF

  ! for stability, set very small (large) numbers to epsilon (1-epsilon)
  p_w = min(max(p, c_eps), 1.0_wp - c_eps)

  ! call pure function to calculate x
  x = f_dst_logistic_ppf_core(p_w, mu_w, scale_w)

  ! issue warning in case of suspicious result
  if (f_utl_is_nan(x)) call s_err_warn(fsml_warning(1))

end function f_dst_logistic_ppf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_logistic_ppf_core(p, mu, scale) result(x)

! ==== Description
!! Percent point function/quantile function for logistic distribution.

! ==== Declarations
  real(wp), intent(in) :: p     !! probability between 0.0 - 1.0
  real(wp), intent(in) :: mu    !! distribution location (mean)
  real(wp), intent(in) :: scale !! distribution scale
  real(wp)             :: x

! ==== Instructions

  ! calculate position based on probability
  x = mu + scale * log(p / (1.0_wp - p))

end function f_dst_logistic_ppf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_llogistic_pdf(x, alpha, beta, loc, logscale) result(fx)

! ==== Description
!! Impure wrapper function for `f_dst_llogistic_pdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: x          !! sample position
  real(wp), intent(in), optional :: alpha      !! distribution log-scale
  real(wp), intent(in), optional :: beta       !! distribution shape
  real(wp), intent(in), optional :: loc        !! distribution log-location
  logical , intent(in), optional :: logscale   !! true returns log densities
  real(wp)                       :: loc_w      !! final value for loc
  real(wp)                       :: alpha_w    !! final value for alpha
  real(wp)                       :: beta_w     !! final value for beta
  logical                        :: logscale_w !! final value of logscale
  real(wp)                       :: fx

! ==== Instructions

! ---- handle input

  ! assume alpha = 1, overwrite if specified
  alpha_w = 1.0_wp
  if (present(alpha)) alpha_w = alpha

  ! assume shape = 1, overwrite if specified
  beta_w = 1.0_wp
  if (present(beta)) beta_w = beta

  ! assume log-location = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale

  ! check if alpha and shape values are valid
  if (alpha_w .le. 0.0_wp .or. beta_w .le. 0.0_wp) then
     call s_err_print(fsml_error(1))
     fx = f_utl_assign_nan()
     return
  endif

  ! check if x value is valid (support x > 0)
  if (x .le. 0.0_wp) then
     fx = 0.0_wp
     return
  endif

! ---- compute PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_llogistic_logpdf_core(x, alpha_w, beta_w, loc_w)
  else
     fx = f_dst_llogistic_pdf_core(x, alpha_w, beta_w, loc_w)
  endif

end function f_dst_llogistic_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_llogistic_pdf_core(x, alpha, beta, loc) result(fx)

! ==== Description
!! Probability density function for log-logistic distribution.

! ==== Declarations
  real(wp), intent(in) :: x     !! sample position
  real(wp), intent(in) :: alpha !! distribution log-scale
  real(wp), intent(in) :: beta  !! distribution shape
  real(wp), intent(in) :: loc   !! distribution log-location
  real(wp)             :: z     !! log-scaled variable
  real(wp)             :: t     !! transformed variable
  real(wp)             :: fx

! ==== Instructions

  ! compute transformed variable
  z = (log(x) - loc) / alpha
  t = exp(beta * z)

  ! calculate probability/fx
  fx = (beta / (alpha * x)) * t / (1.0_wp + t)**2

end function f_dst_llogistic_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_llogistic_logpdf_core(x, alpha, beta, loc) result(lfx)

! ==== Description
!! Log probability density function for log-logistic distribution.

! ==== Declarations
  real(wp), intent(in) :: x     !! sample position
  real(wp), intent(in) :: alpha !! distribution log-scale
  real(wp), intent(in) :: beta  !! distribution shape
  real(wp), intent(in) :: loc   !! distribution log-location
  real(wp)             :: z     !! log-scaled variable
  real(wp)             :: u     !! absolute transformed variable (density is symmetric in log(x))
  real(wp)             :: lfx

! ==== Instructions

  ! calculate log probability/lfx
  if (x .le. 0.0_wp) then
     lfx = f_utl_assign_ninf()
  else
     ! compute transformed variable
     z = (log(x) - loc) / alpha
     u = abs(beta * z)

     lfx = log(beta / alpha) - log(x) - u - 2.0_wp * f_utl_log1p(exp(-u))
  endif

end function f_dst_llogistic_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_llogistic_cdf(x, alpha, beta, loc, tail) result(p)

! ==== Description
!! Impure wrapper function for `f_dst_llogistic_cdf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp)        , intent(in)           :: x       !! sample position
  real(wp)        , intent(in), optional :: alpha   !! distribution log-scale
  real(wp)        , intent(in), optional :: beta    !! distribution shape
  real(wp)        , intent(in), optional :: loc     !! distribution log-location
  character(len=*), intent(in), optional :: tail    !! tail options
  real(wp)                               :: loc_w   !! final value of loc
  real(wp)                               :: alpha_w !! final value of alpha
  real(wp)                               :: beta_w  !! final value of beta
  character(len=16)                      :: tail_w  !! final tail option
  real(wp)                               :: p

! ==== Instructions

  ! assume alpha = 1, overwrite if specified
  alpha_w = 1.0_wp
  if (present(alpha)) alpha_w = alpha

  ! assume shape = 1, overwrite if specified
  beta_w = 1.0_wp
  if (present(beta)) beta_w = beta

  ! assume log-location = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! assume left-tailed, overwrite if specified
  tail_w = "left"
  if (present(tail)) tail_w = tail

  ! check if alpha and shape values are valid
  if (alpha_w .le. 0.0_wp .or. beta_w .le. 0.0_wp) then
     call s_err_print(fsml_error(1))
     p = f_utl_assign_nan()
     return
  endif

  ! check if tail options are valid
  if (tail_w .ne. "left" .and. tail_w .ne. "right" .and. &
     &tail_w .ne. "two"  .and. tail_w .ne. "confidence") then
     call s_err_print(fsml_error(2))
     p = f_utl_assign_nan()
     return
  endif

  ! check if x value is valid (support x > 0)
  if (x .le. 0.0_wp) then
     if (tail_w .eq. "left") then
        p = 0.0_wp
     else if (tail_w .eq. "right") then
        p = 1.0_wp
     else
        p = 0.0_wp
     endif
     return
  endif

! ---- compute CDF

  ! call pure function to calculate probability integral
  p = f_dst_llogistic_cdf_core(x, alpha_w, beta_w, loc_w, tail_w)

end function f_dst_llogistic_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_llogistic_cdf_core(x, alpha, beta, loc, tail) result(p)

! ==== Description
!! Cumulative distribution function for log-logistic distribution.

! ==== Declarations
  real(wp)        , intent(in) :: x     !! sample position
  real(wp)        , intent(in) :: alpha !! distribution log-scale
  real(wp)        , intent(in) :: beta  !! distribution shape
  real(wp)        , intent(in) :: loc   !! distribution log-location
  character(len=*), intent(in) :: tail  !! tail options
  real(wp)                     :: z     !! log-scaled variable
  real(wp)                     :: t     !! transformed variable
  real(wp)                     :: p

! ==== Instructions

  ! compute transformed variable
  z = (log(x) - loc) / alpha
  t = exp(beta * z)

  ! compute integral (left tailed)
  p = t / (1.0_wp + t)

  ! tail options
  select case(tail)
     case("left")
        p = p
     case("right")
        p = 1.0_wp - p
     case("two")
        if (z .gt. 0.0_wp) then
           p = 2.0_wp * (1.0_wp - p)
        else
           p = 2.0_wp * p
        endif
     case("confidence")
        if (z .gt. 0.0_wp) then
           p = 1.0_wp - 2.0_wp * (1.0_wp - p)
        else
           p = 1.0_wp - 2.0_wp * p
        endif
  end select

end function f_dst_llogistic_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_llogistic_ppf(p, alpha, beta, loc) result(x)

! ==== Description
!! Impure wrapper function for `f_dst_llogistic_ppf_core`.
!! Handles optional arguments and invalid values for arguments.

! ==== Declarations
  real(wp), intent(in)           :: p       !! probability between 0.0 - 1.0
  real(wp), intent(in), optional :: alpha   !! distribution log-scale
  real(wp), intent(in), optional :: beta    !! distribution shape
  real(wp), intent(in), optional :: loc     !! distribution log-location
  real(wp)                       :: p_w     !! final value of p
  real(wp)                       :: loc_w   !! final value of loc
  real(wp)                       :: alpha_w !! final value of alpha
  real(wp)                       :: beta_w  !! final value of beta
  real(wp)                       :: x

! ==== Instructions

  ! assume alpha = 1, overwrite if specified
  alpha_w = 1.0_wp
  if (present(alpha)) alpha_w = alpha

  ! assume shape = 1, overwrite if specified
  beta_w = 1.0_wp
  if (present(beta)) beta_w = beta

  ! assume log-location = 0, overwrite if specified
  loc_w = 0.0_wp
  if (present(loc)) loc_w = loc

  ! check if alpha and shape values are valid
  if (alpha_w .le. 0.0_wp .or. beta_w .le. 0.0_wp) then
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

  ! check if p value is valid
  if (p .le. 0.0_wp .or. p .ge. 1.0_wp) then
     call s_err_print(fsml_error(1))
     x = f_utl_assign_nan()
     return
  endif

! ---- compute PPF

  ! for stability, set very small (large) numbers to epsilon (1-epsilon)
  p_w = min(max(p, c_eps), 1.0_wp - c_eps)

  ! call pure function to calculate x
  x = f_dst_llogistic_ppf_core(p_w, alpha_w, beta_w, loc_w)

  ! issue warning in case of suspicious result
  if (f_utl_is_nan(x)) call s_err_warn(fsml_warning(1))

end function f_dst_llogistic_ppf


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_llogistic_ppf_core(p, alpha, beta, loc) result(x)

! ==== Description
!! Percent point function/quantile function for log-logistic distribution.

! ==== Declarations
  real(wp), intent(in) :: p     !! probability between 0.0 - 1.0
  real(wp), intent(in) :: alpha !! distribution log-scale
  real(wp), intent(in) :: beta  !! distribution shape
  real(wp), intent(in) :: loc   !! distribution log-location
  real(wp)             :: x

! ==== Instructions

  ! calculate position based on probability (log-alpha inversion)
  x = exp(loc + (alpha / beta) * log(p / (1.0_wp - p)))

end function f_dst_llogistic_ppf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_mvnorm_pdf(x, mu, sigma, logscale) result(fx)

! ==== Description
!! Multivariate normal PDF:
!!
!! Evaluates:
!!
!!   f(x) = exp(-0.5 * (n*log(2*pi) + log(det(sigma))
!!                   + (x-mu)'*inverse(sigma)*(x-mu)))
!!
!! The Cholesky factorisation is used to avoid explicitly calculating
!! the inverse covariance matrix.

! ==== Declarations
  real(wp), intent(in)           :: x(:)         !! observation vector
  real(wp), intent(in), optional :: mu(:)        !! mean vector
  real(wp), intent(in), optional :: sigma(:,:)   !! covariance matrix
  logical , intent(in), optional :: logscale     !! true returns log densities
  real(wp)                       :: fx           !! resulting probability density
  real(wp), allocatable          :: mu_w(:)      !! working mean vector
  real(wp), allocatable          :: sigma_w(:,:) !! working covariance matrix
  logical                        :: logscale_w   !! final value of logscale
  real(wp)                       :: tol          !! tolerance for covariance symmetry check
  integer(i4)                    :: n            !! dimension of distribution
  integer(i4)                    :: i            !! loop index

! ==== Instructions

  ! determine the distribution dimension
  n = size(x)

  ! reject zero-dimensional input
  if (n .lt. 1) then
     fx = f_utl_assign_nan()
     call s_err_print(fsml_error(1))
     return
  endif

  ! reject non-finite observations
  if (.not. all(ieee_is_finite(x))) then
     fx = f_utl_assign_nan()
     call s_err_print(fsml_error(5))
     return
  endif

! ---- pass optional mean vector

  ! allocate and initialise the mean vector
  allocate(mu_w(n))
  mu_w = 0.0_wp

  ! pass mean vector if present
  if (present(mu)) then

     ! check dimension
     if (size(mu) .ne. n) then
        fx = f_utl_assign_nan()
        call s_err_print(fsml_error(4))
        return
     endif

     ! reject non-finite mean values
     if (.not. all(ieee_is_finite(mu))) then
        fx = f_utl_assign_nan()
        call s_err_print(fsml_error(5))
        return
     endif

     mu_w = mu
  endif

! ---- pass optional covariance matrix

  ! allocate and initialise covariance matrix
  allocate(sigma_w(n,n))
  sigma_w = 0.0_wp

  ! pass covariance matrix if present
  if (present(sigma)) then

     ! check covariance dimensions
     if (size(sigma,1) .ne. n .or. size(sigma,2) .ne. n) then
        fx = f_utl_assign_nan()
        call s_err_print(fsml_error(4))
        return
     endif

     ! reject non-finite covariance values
     if (.not. all(ieee_is_finite(sigma))) then
        fx = f_utl_assign_nan()
        call s_err_print(fsml_error(5))
        return
     endif

     ! calculate a scale-dependent symmetry tolerance
     tol = 100.0_wp * epsilon(1.0_wp) * max(1.0_wp, maxval(abs(sigma)))

     ! reject asymmetric covariance matrices
     if (maxval(abs(sigma-transpose(sigma))) .gt. tol) then
        fx = f_utl_assign_nan()
        return
     endif

     ! remove negligible floating-point asymmetry
     sigma_w = 0.5_wp * (sigma + transpose(sigma))

  else

     ! use the identity matrix as default covariance
     do i = 1, n
        sigma_w(i,i) = 1.0_wp
     enddo

  endif

! ---- check if log is to be returned

  ! assume logscale = .false., overwrite if specified
  logscale_w = .false.
  if (present(logscale)) logscale_w = logscale


! ---- calculate PDF

  ! call pure function to calculate log fx or fx
  if (logscale_w) then
     fx = f_dst_mvnorm_logpdf_core(x, mu_w, sigma_w)
  else
     fx = f_dst_mvnorm_pdf_core(x, mu_w, sigma_w)
  endif

  ! issue warning in case of suspicious result
  if ( any([( f_utl_is_nan(x(i)), i=1,size(x) )]) ) then
     call s_err_warn(fsml_warning(1))
  endif

end function f_dst_mvnorm_pdf


! ==================================================================== !
! -------------------------------------------------------------------- !
pure function f_dst_mvnorm_pdf_core(x, mu, sigma) result(fx)

! ==== Description
!! Multivariate normal PDF:
!!
!! Evaluates:
!!
!!   f(x) = exp(-0.5 * (n*log(2*pi) + log(det(sigma))
!!          + (x-mu)'*inverse(sigma)*(x-mu)))
!!
!! Solves:
!!
!!   L*y = x-mu
!!
!! Then:
!!
!!   (x-mu)'*inverse(sigma)*(x-mu) = y'y
!!
!! The log determinant is calculated from the Cholesky diagonal:
!!
!!   log(det(sigma)) = 2*sum(log(L(i,i))).
!!
!! The Cholesky factorisation is used to avoid explicitly calculating
!! the inverse covariance matrix.

! ==== Declarations
  real(wp), intent(in)    :: x(:)       !! observation vector
  real(wp), intent(in)    :: mu(:)      !! mean vector
  real(wp), intent(in)    :: sigma(:,:) !! covariance matrix
  real(wp)                :: fx         !! resulting density
  real(wp)                :: d(size(x)) !! centered observation vector
  real(wp)                :: y(size(x)) !! solution of the forward-substitution system
  real(wp)                :: log_det    !! logarithm of the covariance determinant
  real(wp)                :: log_pdf    !! logarithm of the probability density
  real(wp), allocatable   :: l(:,:)     !! lower-triangular Cholesky factor
  type(linalg_state_type) :: state      !! status returned by Cholesky factorisation
  integer(i4)             :: n          !! distribution dimension
  integer(i4)             :: i          !! row index for forward substitution
  integer(i4)             :: j          !! column index for forward substitution

! ==== Instructions

  ! get dimension
  n = size(x)

  ! calculate anomalies
  d = x - mu

! ---- Cholesky factorisation

  ! allocate the Cholesky factor
  allocate(l(n,n))

  ! factorise sigma = L*transpose(L)
  call cholesky(sigma, l, lower=.true., err=state)

  ! reject covariance matrix that is not positive definite
  if (state%error()) then
    fx = f_utl_assign_nan()
    return
  endif

! ---- L*y = d

  ! initialise y for forward-substitution solution
  y = 0.0_wp

  ! solve L*y = d
  do i = 1, n
      ! start with centered observation
      y(i) = d(i)
      ! subtract contributions from previously solved components
      do j = 1, i-1
          y(i) = y(i) - l(i,j) * y(j)
      enddo
      ! divide by diagonal Cholesky element
      y(i) = y(i) / l(i,i)
  enddo

  ! calculate log(det(sigma))
  log_det = 0.0_wp

  do i = 1, n
     log_det = log_det + 2.0_wp * log(l(i,i))
  enddo

  ! calculate the log-density
  log_pdf = -0.5_wp * ( real(n,wp) * &
          & log( 2.0_wp * c_pi ) + &
          & log_det + dot_product(y,y) )

  ! convert the log-density to the ordinary density
  fx = exp(log_pdf)

end function f_dst_mvnorm_pdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
pure function f_dst_mvnorm_logpdf_core(x, mu, sigma) result(lfx)

! ==== Description
!! Multivariate normal log PDF:
!!
!! Evaluates:
!!
!!   log f(x) = -0.5 * (n*log(2*pi) + log(det(sigma))
!!              + (x-mu)'*inverse(sigma)*(x-mu))
!!
!! Solves:
!!
!!   L*y = x-mu
!!
!! Then:
!!
!!   (x-mu)'*inverse(sigma)*(x-mu) = y'y
!!
!! The log determinant is calculated from the Cholesky diagonal:
!!
!!   log(det(sigma)) = 2*sum(log(L(i,i))).
!!
!! The Cholesky factorisation is used to avoid explicitly calculating
!! the inverse covariance matrix.

! ==== Declarations
  real(wp), intent(in)    :: x(:)       !! observation vector
  real(wp), intent(in)    :: mu(:)      !! mean vector
  real(wp), intent(in)    :: sigma(:,:) !! covariance matrix
  real(wp)                :: lfx        !! resulting log density
  real(wp)                :: d(size(x)) !! centered observation vector
  real(wp)                :: y(size(x)) !! solution of the forward-substitution system
  real(wp)                :: log_det    !! logarithm of the covariance determinant
  real(wp), allocatable   :: l(:,:)     !! lower-triangular Cholesky factor
  type(linalg_state_type) :: state      !! status returned by Cholesky factorisation
  integer(i4)             :: n          !! distribution dimension
  integer(i4)             :: i          !! row index for forward substitution
  integer(i4)             :: j          !! column index for forward substitution

! ==== Instructions

  ! get dimension
  n = size(x)

  ! calculate anomalies
  d = x - mu

! ---- Cholesky factorisation

  ! allocate the Cholesky factor
  allocate(l(n,n))

  ! factorise sigma = L*transpose(L)
  call cholesky(sigma, l, lower=.true., err=state)

  ! reject covariance matrix that is not positive definite
  if (state%error()) then
    lfx = f_utl_assign_nan()
    return
  endif

! ---- L*y = d

  ! initialise y for forward-substitution solution
  y = 0.0_wp

  ! solve L*y = d
  do i = 1, n
      ! start with centered observation
      y(i) = d(i)
      ! subtract contributions from previously solved components
      do j = 1, i-1
          y(i) = y(i) - l(i,j) * y(j)
      enddo
      ! divide by diagonal Cholesky element
      y(i) = y(i) / l(i,i)
  enddo

  ! calculate log(det(sigma))
  log_det = 0.0_wp

  do i = 1, n
     log_det = log_det + 2.0_wp * log(l(i,i))
  enddo

  ! calculate the log-density
  lfx = -0.5_wp * ( real(n,wp) * &
      & log( 2.0_wp * c_pi ) + &
      & log_det + dot_product(y,y) )

end function f_dst_mvnorm_logpdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
impure function f_dst_mvnorm_cdf(x, mu, sigma, abs_tol, rel_tol, &
                               & max_samples) result(fx)

! ==== Description
!! Multivariate normal CDF:
!!
!! Evaluates the lower-orthant probability:
!!
!!   F(x) = P(X(1) <= x(1), ..., X(n) <= x(n)).
!!
!! The default mean is zero and the default covariance matrix is the
!! identity matrix.
!!
!! Numerical integration is performed using Genz's sequential
!! conditioning transformation and randomly shifted Halton points.

! ==== Declarations
  real(wp)   , intent(in)             :: x(:)          !! observation vector
  real(wp)   , intent(in) , optional  :: mu(:)         !! mean vector
  real(wp)   , intent(in) , optional  :: sigma(:,:)    !! covariance matrix
  real(wp)   , intent(in) , optional  :: abs_tol       !! absolute integration tolerance
  real(wp)   , intent(in) , optional  :: rel_tol       !! relative integration tolerance
  integer(i4), intent(in) , optional  :: max_samples   !! maximum Halton points per replicate
  real(wp)                            :: fx            !! resulting cumulative probability
  real(wp)   , allocatable            :: mu_w(:)       !! working mean vector
  real(wp)   , allocatable            :: sigma_w(:,:)  !! working covariance matrix
  real(wp)   , allocatable            :: shifts(:,:)   !! random shifts for Halton points
  real(wp)                            :: abs_tol_w     !! working absolute tolerance
  real(wp)                            :: rel_tol_w     !! working relative tolerance
  real(wp)                            :: tol           !! covariance symmetry tolerance
  integer(i4)                         :: max_samples_w !! working maximum sample count
  integer(i4)                         :: n             !! distribution dimension
  integer(i4)                         :: n_rep         !! number of independent replicates
  integer(i4)                         :: i             !! loop index

! ==== Instructions

! ---- parameters and defaults
  n_rep         = 8_i4      ! no. of independent randomised replicates
  abs_tol_w     = 1.0e-5_wp ! absolute tolerance
  rel_tol_w     = 1.0e-5_wp ! relative tolerance
  max_samples_w = 16384_i4  ! max no. of samples per replicate

! ---- handle invalid x

  ! determine the distribution dimension
  n = size(x)

  ! reject zero-dimensional input
  if (n .lt. 1) then
     fx = f_utl_assign_nan()
     call s_err_print(fsml_error(1))
     return
  endif

  ! reject non-finite observations
  if (.not. all(ieee_is_finite(x))) then
     fx = f_utl_assign_nan()
     call s_err_print(fsml_error(5))
     return
  endif

! ---- pass optional mean vector

  ! allocate and initialise the mean vector
  allocate(mu_w(n))
  mu_w = 0.0_wp

  ! pass mean vector if present
  if (present(mu)) then

     ! check dimension
     if (size(mu) .ne. n) then
        fx = f_utl_assign_nan()
        call s_err_print(fsml_error(4))
        return
     endif

     ! reject non-finite mean values
     if (.not. all(ieee_is_finite(mu))) then
        fx = f_utl_assign_nan()
        call s_err_print(fsml_error(5))
        return
     endif

     mu_w = mu
  endif

! ---- pass optional covariance matrix

  ! allocate and initialise covariance matrix
  allocate(sigma_w(n,n))
  sigma_w = 0.0_wp

  ! pass covariance matrix if present
  if (present(sigma)) then

     ! check covariance dimensions
     if (size(sigma,1) .ne. n .or. size(sigma,2) .ne. n) then
        fx = f_utl_assign_nan()
        call s_err_print(fsml_error(4))
        return
     endif

     ! reject non-finite covariance values
     if (.not. all(ieee_is_finite(sigma))) then
        fx = f_utl_assign_nan()
        call s_err_print(fsml_error(5))
        return
     endif

     ! calculate a scale-dependent symmetry tolerance
     tol = 100.0_wp * epsilon(1.0_wp) * max(1.0_wp, maxval(abs(sigma)))

     ! reject asymmetric covariance matrices
     if (maxval(abs(sigma-transpose(sigma))) .gt. tol) then
        fx = f_utl_assign_nan()
        return
     endif

     ! remove negligible floating-point asymmetry
     sigma_w = 0.5_wp * (sigma + transpose(sigma))

  else

     ! use the identity matrix as default covariance
     do i = 1, n
        sigma_w(i,i) = 1.0_wp
     enddo
  endif

! ---- pass optional integration controls

  ! pass absolute tolerance if present
  if (present(abs_tol)) abs_tol_w = abs_tol

  ! reject invalid absolute tolerance
  if (.not. ieee_is_finite(abs_tol_w) .or. abs_tol_w .le. 0.0_wp) then
     fx = f_utl_assign_nan()
     call s_err_print(fsml_error(1))
     return
  endif

  ! pass relative tolerance if present
  if (present(rel_tol)) rel_tol_w = rel_tol

  ! reject invalid relative tolerance
  if (.not. ieee_is_finite(rel_tol_w) .or. rel_tol_w .lt. 0.0_wp) then
     fx = f_utl_assign_nan()
     call s_err_print(fsml_error(1))
     return
  endif

  ! pass maximum number of samples if present
  if (present(max_samples)) max_samples_w = max_samples

  ! reject insufficient maximum sample count
  if (max_samples_w .lt. 16_i4) then
     fx = f_utl_assign_nan()
     call s_err_print(fsml_error(1))
     return
  endif

! ---- initialise randomised integration

  ! allocate random shifts for the Halton sequence
  allocate(shifts(n-1, n_rep))

  ! generate independent random shifts
  call random_number(shifts)

! ---- calculate CDF

  ! calculate multivariate normal CDF
  fx = f_dst_mvnorm_cdf_core(x, mu_w, sigma_w, shifts, &
                           & abs_tol_w, rel_tol_w, max_samples_w)

end function f_dst_mvnorm_cdf


! ==================================================================== !
! -------------------------------------------------------------------- !
pure function f_dst_mvnorm_cdf_core(x, mu, sigma, shifts, abs_tol, &
                                  & rel_tol, max_samples) result(fx)

! ==== Description
!! Multivariate normal CDF core:
!!
!! Evaluates the lower-orthant probability:
!!
!!   F(x) = P(X(1) <= x(1), ..., X(n) <= x(n)).
!!
!! The covariance matrix is factorised as:
!!
!!   sigma = L*transpose(L).
!!
!! The resulting Cholesky factor is used by the Genz sequential
!! conditioning transformation.
!!
!! The numerical integration uses randomly shifted Halton points,
!! antithetic sampling, and adaptive sample allocation.
!!
!! Integration estimates from independent replicates are combined
!! using the general numerical integration procedure.

! ==== Declarations
  real(wp)   , intent(in) :: x(:)           !! observation vector
  real(wp)   , intent(in) :: mu(:)          !! mean vector
  real(wp)   , intent(in) :: sigma(:,:)     !! covariance matrix
  real(wp)   , intent(in) :: shifts(:,:)    !! random shifts for Halton points
  real(wp)   , intent(in) :: abs_tol        !! absolute integration tolerance
  real(wp)   , intent(in) :: rel_tol        !! relative integration tolerance
  integer(i4), intent(in) :: max_samples    !! maximum Halton points per replicate
  real(wp)                :: fx             !! resulting cumulative probability
  real(wp)                :: d(size(x))     !! centered observation vector
  real(wp), allocatable   :: l(:,:)         !! lower-triangular Cholesky factor
  real(wp), allocatable   :: points(:,:)    !! Halton integration points
  real(wp), allocatable   :: repl_est(:)    !! estimates from independent replicates
  real(wp)                :: estimate       !! current integral estimate
  real(wp)                :: val            !! integrand value
  type(linalg_state_type) :: state          !! Cholesky factorisation status
  integer(i4)             :: n              !! distribution dimension
  integer(i4)             :: n_rep          !! number of independent replicates
  integer(i4)             :: n_samples      !! current number of Halton points
  integer(i4)             :: r              !! replicate index
  integer(i4)             :: i              !! integration point index

! ==== Instructions

  ! get dimension
  n = size(x)

  ! get number of independent replicates
  n_rep = size(shifts,2)

  ! calculate anomalies
  d = x - mu

! ---- Cholesky factorisation

  ! allocate the Cholesky factor
  allocate(l(n,n))

  ! factorise sigma = L*transpose(L)
  call cholesky(sigma, l, lower=.true., err=state)

  ! reject covariance matrix that is not positive definite
  if (state%error()) then
     fx = f_utl_assign_nan()
     return
  endif

! ---- univariate normal CDF

  ! evaluate the exact univariate normal CDF
  if (n .eq. 1) then
     fx = f_dst_norm_cdf_core(d(1), mu=0.0_wp, sigma=l(1,1), tail="left")
     return
  endif

! ---- adaptive randomised quasi-Monte Carlo integration

  ! initialise and allocate
  n_samples = min(256_i4,max_samples) ! number of Halton points
  allocate(points(n-1,n_samples))     ! integration points
  allocate(repl_est(n_rep))           ! independent replicate estimates

  ! repeat integration with increasing sample counts
  do
     ! calculate an estimate for each randomised replicate
     do r = 1, n_rep

        ! generate randomly shifted Halton points
        call f_utl_halton(n_samples, shifts(:,r), points)
        ! initialise replicate estimate
        repl_est(r) = 0.0_wp

        ! evaluate the integrand at each integration point
        do i = 1, n_samples
           ! calculate ordinary integrand contribution
           val = f_dst_mvnorm_genz_core(d, l, points(:,i))
           ! accumulate ordinary contribution
           repl_est(r) = repl_est(r) + val
           ! calculate antithetic integrand contribution
           val = f_dst_mvnorm_genz_core(d, l, 1.0_wp - points(:,i))
           ! accumulate antithetic contribution
           repl_est(r) = repl_est(r) + val
        enddo

        ! calculate replicate integral estimate
        repl_est(r) = repl_est(r) / (2.0_wp * real(n_samples,wp))
     enddo

     ! combine replicate estimates and calculate standard error
     estimate = f_utl_genz_integral(repl_est)
     ! stop if the maximum sample count has been reached
     if (n_samples .ge. max_samples) exit

     ! double the sample count without integer overflow
     if (n_samples .gt. max_samples/2_i4) then
        n_samples = max_samples
     else
        n_samples = 2_i4 * n_samples
     endif

     ! resize integration points for the next iteration
     deallocate(points)
     allocate(points(n-1, n_samples))

  enddo

  ! assign the final probability estimate
  fx = max(0.0_wp,min(1.0_wp, estimate))

  contains

  ! -------------------------------------------------------------------- !
  pure function f_dst_mvnorm_genz_core(d, l, u) result(val)

     ! ==== Description
     !! Multivariate normal Genz integrand:
     !!
     !! Evaluates the product of conditional normal probabilities using
     !! the sequential conditioning transformation.
     !!
     !! For each dimension:
     !!
     !!   a(i) = (d(i)-sum(L(i,j)*z(j), j=1,...,i-1))/L(i,i)
     !!
     !!   w(i) = Phi(a(i)).
     !!
     !! The next conditional normal variable is generated using:
     !!
     !!   z(i) = Phi_inverse(u(i)*w(i)).
     !!
     !! The resulting integrand is:
     !!
     !!   g(u) = product(w(i), i=1,...,n).

     ! ==== Declarations
     real(wp), intent(in) :: d(:)       !! centered observation vector
     real(wp), intent(in) :: l(:,:)     !! lower-triangular Cholesky factor
     real(wp), intent(in) :: u(:)       !! integration point in the unit hypercube
     real(wp)             :: val        !! resulting integrand value
     real(wp)             :: a          !! conditional standardised upper bound
     real(wp)             :: w          !! conditional normal probability
     real(wp)             :: p          !! transformed probability for inverse CDF
     real(wp)             :: z(size(d)) !! sequentially generated normal variables
     integer(i4)          :: n          !! distribution dimension
     integer(i4)          :: i          !! row index
     integer(i4)          :: j          !! column index

     ! ==== Instructions

     ! get dimension
     n = size(d)

     ! initialise
     z   = 0.0_wp ! sequential normal vector
     val = 1.0_wp ! integrand

     ! apply sequential conditioning transformation
     do i = 1, n

        ! initialise conditional upper bound
        a = d(i)

        ! subtract contributions from previously generated components
        do j = 1, i-1
           a = a - l(i,j)*z(j)
        enddo

        ! standardise the conditional upper bound
        a = a/l(i,i)
        ! calculate conditional normal probability
        w = f_dst_norm_cdf_core(a, mu=0.0_wp, sigma=1.0_wp, tail="left")
        ! accumulate conditional probability
        val = val * w

        ! generate next normal component when required
        if (i .lt. n) then
           ! transform integration coordinate
           p = u(i) * w
           ! keep probability strictly inside the unit interval
           p = max(nearest(0.0_wp,1.0_wp), &
             & min(nearest(1.0_wp,-1.0_wp),p))
           ! calculate conditional normal quantile
           z(i) = f_dst_norm_ppf_core(p, mu=0.0_wp, sigma=1.0_wp)
        endif
     enddo

  end function f_dst_mvnorm_genz_core

end function f_dst_mvnorm_cdf_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_gammai_core(x, a) result(p)

! ==== Description
!! Incomplete gamma function (lower). Needed by gamma and chi-squared cdf.
!! Uses Fortran 2008+ intrinsics.

! ==== Declarations
  real(wp), intent(in)   :: x                     !! integration limit
  real(wp), intent(in)   :: a                     !! shape parameter
  real(wp)               :: p                     !! probability
  real(wp)               :: sum, term, lngamma_a
  real(wp)               :: ap, del, b, c, d, h
  real(wp)   , parameter :: eps = 1.0e-12_wp      !! convergence threshold
  real(wp)   , parameter :: fpmin = 1.0e-30_wp    !! small number to prevent division by zero
  integer(i4), parameter :: i_max = c_bisect_i    !! max. number of iterations
  integer(i4)            :: i

! ==== Instructions
  if (x .lt. 0.0_wp .or. a .le. 0.0_wp) then
     p = 0.0_wp
     return
  endif

  if (x .eq. 0.0_wp) then
     p = 0.0_wp
     return
  endif

  lngamma_a = log(gamma(a))

  if (x .lt. a + 1.0_wp) then
     ! use series expansion
     sum = 1.0_wp / a
     term = sum
     ap = a
     do
        ap = ap + 1.0_wp
        term = term * x / ap
        sum = sum + term
        if (abs(term) .lt. abs(sum) * eps) exit
     enddo
     p = sum * exp(-x + a * log(x) - lngamma_a)
  else
     ! use continued fraction expansion
     b = x + 1.0_wp - a
     c = 1.0_wp / fpmin
     d = 1.0_wp / b
     h = d
     i = 1
     do
       i = i + 1
       if (mod(i, 2) .eq. 0) then
          del = (i / 2) * (a - (i / 2))
       else
          del = -((i - 1) / 2) * ((i - 1) / 2)
       endif
       b = b + 2.0_wp
       d = del * d + b
       if (abs(d) .lt. fpmin) d = fpmin
       c = b + del / c
       if (abs(c) .lt. fpmin) c = fpmin
       d = 1.0_wp / d
       h = h * d * c
       if (abs(d * c - 1.0_wp) .lt. eps) exit
    enddo
    p = 1.0_wp - exp(-x + a * log(x) - lngamma_a) * h
  endif

end function f_dst_gammai_core


! ==================================================================== !
! -------------------------------------------------------------------- !
elemental function f_dst_betai_core(x, a, b) result(betai)

! ==== Description
!! Computes the regularised incomplete beta function. beta_inc and beta_cf
!! algorithms are based on several public domain Fortran and C code,
!! Lentz's algorithm (1976), and modified to use 2008+ intrinsics.

! ==== Declarations
  real(wp), intent(in) :: x      !! upper limit of integral
  real(wp), intent(in) :: a, b   !! shape parameters for beta dist.
  real(wp)             :: betai  !! regularised incomplete beta function
  real(wp)             :: lnbeta !! log of beta function
  real(wp)             :: bt     !! pre-multiplier
  real(wp)             :: cf     !! continued fraction

! ==== Instructions

  ! handle edge cases
  if (x .le. 0.0_wp) then
     betai = 0.0_wp
     return
  elseif (x .ge. 1.0_wp) then
     betai = 1.0_wp
     return
  elseif (a .le. 0.0_wp .or. b .le. 0.0_wp) then
     betai = 0.0_wp  ! alternative: signal an error
     return
  endif

  ! compute log(beta(a, b)) for numerical stability
  ! NOTE: no intrinsic log_beta function; could improve
  lnbeta = log_gamma(a) + log_gamma(b) - log_gamma(a + b)

  ! avoid problems from large a/b
  bt = exp(a * log(x) + b * log(1.0_wp - x) - lnbeta)

  ! switch x with 1-x for num. stability if x > (a+1)/(a+b+2)
  if (x .lt. (a + 1.0_wp) / (a + b + 2.0_wp)) then
    cf = betai_cf_core(x, a, b)
    betai = bt * cf / a
  else
    cf = betai_cf_core(1.0_wp - x, b, a)
    betai = 1.0_wp - bt * cf / b
  endif

  contains

  ! ------------------------------------------------------------------ !
  elemental function betai_cf_core(x, a, b) result(cf)

     ! ==== Description
     !! computes the continued fraction expansion of incomplete beta function.
     !! Based on Lentz's algorithm (1976)

     ! ==== Declarations
     real(wp), intent(in)   :: x                  !! upper limit of integral
     real(wp), intent(in)   :: a, b               !! shape parameters for beta dist.
     real(wp)               :: cf                 !! continued fraction
     real(wp)               :: c, d
     real(wp)               :: aa, del, qab, qam, qap
     real(wp)   , parameter :: eps   = 1.0e-14_wp !! Convergence threshold (how close to 1 the fractional delta must be to stop iterating)
     real(wp)   , parameter :: fpmin = 1.0e-30_wp !! small number to prevent division by zero
     integer(i4), parameter :: i_max = c_bisect_i !! max. number of iterations
     integer(i4)            :: i

     ! ==== Instructions

     ! starting conditions
     qab = a + b
     qap = a + 1.0_wp
     qam = a - 1.0_wp

     c = 1.0_wp
     d = 1.0_wp - qab * x / qap
     if (abs(d) .lt. fpmin) d = fpmin
     d = 1.0_wp / d
     cf = d

     ! iterative approx.
     do i = 1, i_max
        ! even term
        aa = i * (b - i) * x / ((qam + 2.0_wp * i) * (a + 2.0_wp * i))
        d = 1.0_wp + aa * d
        if (abs(d) .lt. fpmin) d = fpmin
        c = 1.0_wp + aa / c
        if (abs(c) .lt. fpmin) c = fpmin
        d = 1.0_wp / d
        cf = cf * d * c

        ! odd term
        aa = -(a + i) * (qab + i) * x / ((a + 2.0_wp * i) * (qap + 2.0_wp * i))
        d = 1.0_wp + aa * d
        if (abs(d) .lt. fpmin) d = fpmin
        c = 1.0_wp + aa / c
        if (abs(c) .lt. fpmin) c = fpmin
        d = 1.0_wp / d
        del = d * c
        cf = cf * del

        ! check if fractional delta against convergence threshold
        if (abs(del - 1.0_wp) .lt. eps) exit
     enddo

  end function betai_cf_core

end function f_dst_betai_core

end module fsml_dst
