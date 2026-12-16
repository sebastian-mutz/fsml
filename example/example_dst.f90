program example_dst

! |--------------------------------------------------------------------|
! | fsml - fortran statistics and machine learning library             |
! |                                                                    |
! | about                                                              |
! | -----                                                              |
! | Examples for distributions functions (dst module)                  |
! |                                                                    |
! | license : MIT                                                      |
! | author  : Sebastian G. Mutz (sebastian@sebastianmutz.com)          |
! |--------------------------------------------------------------------|

  use :: fsml
  use :: fsml_ini ! import wp; alternatively: iso_fortran_env, wp => real64

  implicit none

  print*

  ! ---- Normal Distribution

  print*, "> normal distribution"

  ! standardised normal pdf with x=1
  print*, fsml_norm_pdf(1.0_wp, mu=0.0_wp, sigma=1.0_wp)
  ! 0.24197072451914337

  ! normal distribution pdf with x=1.0; computed from log density
  print*, exp(fsml_norm_pdf(1.0_wp, mu=0.0_wp, sigma=1.0_wp, logscale=.true.))
  ! 0.24197072451914337

  ! normal distribution pdf with x=0.5, mu=0.4 and sigma=1.2
  print*, fsml_norm_pdf(0.5_wp, mu=0.4_wp, sigma=1.2_wp)
  ! 0.33129955521528498

  ! normal distribution cdf with x=2.3, mu=0.0 and signma=1.0
  print*, fsml_norm_cdf(2.3_wp, mu=0.0_wp, sigma=1.0_wp, tail="left")
  ! 0.98927588997832416

  ! normal distribution ppf with p=0.3, mu=0.0 and signma=1.0
  print*, fsml_norm_ppf(0.3_wp, mu=0.0_wp, sigma=1.0_wp)
  ! -0.52440051270878030




  print*

  ! ---- Student T Distribution

  print*, "> student t distribution"

  ! standard t pdf with x=1.5 and df=10
  print*, fsml_t_pdf(1.5_wp, df=10.0_wp, mu=0.0_wp, sigma=1.0_wp)
  ! 0.12744479428709160

  ! t distribution pdf with x=0.5, df=200, ~mu=0.8 and ~sigma=1.2
  ! similar to norm due to high df
  print*, fsml_t_pdf(0.5_wp, df=200.0_wp, mu=0.4_wp, sigma=1.2_wp)
  ! 0.33087996676641318

  ! get confidence interval with t distribution cdf with x=2.3, df=10, ~mu=0.0 and ~signma=1.0
  print*, fsml_t_cdf(2.3_wp, df=10.0_wp, mu=0.0_wp, sigma=1.0_wp, tail="confidence")
  ! 0.95574568671571991

  ! t distribution ppf with p=0.9, df=15, ~mu=0.0 and ~signma=1.0
  print*, fsml_t_ppf(0.9_wp, df=15.0_wp, mu=0.0_wp, sigma=1.0_wp)
  ! 1.3406056078565598

  print*

  ! ---- Gamma Distribution

  print*, "> gamma distribution"

  ! standard gamma pdf with x=2.3, defaults for shape parameters (alpha=1.0, beta=1.0) and loc
  print*, fsml_gamma_pdf(2.3_wp, alpha=1.0_wp, beta=1.0_wp, loc=0.0_wp)
  ! 0.10025884372280375

  ! standard gamma pdf with x=2.3, defaults for shape parameters and location shift loc=0.5
  print*, fsml_gamma_pdf(2.3_wp, alpha=1.0_wp, beta=1.0_wp, loc=0.5_wp)
  ! 0.16529888822158656

  ! gamma cdf with x=1.2, alpha=1.2, beta=0.6 and no location shift, and right end of the tail (survival function)
  print*, fsml_gamma_cdf(1.2_wp, alpha=1.2_wp, beta=0.6_wp, loc=0.0_wp, tail="right")
  ! 0.18230123290900657

  ! gamma ppf for p=0.5, alpha=0.5, beta=1.1 and no location shift
  print*, fsml_gamma_ppf(0.5_wp, alpha=0.5_wp, beta=1.1_wp, loc=0.0_wp)
  ! 0.25021503271636902


  print*

  ! ---- Exponential Distribution

  print*, "> exponential distribution"

  ! standard exponential pdf with x=1.3 and defaults for lambda=1.0 and loc=0.0
  print*, fsml_exp_pdf(1.3_wp, lambda=1.0_wp, loc=0.0_wp)
  ! 0.27253179303401259

  ! exponential pdf with x=1.3 and defaults for lambda=0.2 and loc=1.0
  print*, fsml_exp_pdf(1.3_wp, lambda=0.2_wp, loc=1.0_wp)
  ! 0.18835290671684976

  ! exponential cdf with x=0.1 and defaults for lambda=1.0 and loc=0.0
  print*, fsml_exp_cdf(1.3_wp, lambda=1.0_wp, loc=0.0_wp)
  ! 0.72746820696598746

  ! exponential ppf with p=0.95 and defaults for lambda=1.0 and loc=0.0
  print*, fsml_exp_ppf(0.5_wp, lambda=1.0_wp, loc=0.0_wp)
  ! 0.69314718055931490

  print*

  ! ---- Chi-Squared Distribution

  print*, "> chi-squared distribution"

  ! chi squared pdf with x=20.0, df=20, loc=0.5 and scale=1.0
  print*, fsml_chi2_pdf(20.0_wp, df=20.0_wp, loc=0.5_wp, scale=1.0_wp)
  ! 6.3955413942221373E-002

  ! chi squared pdf with x=5.1, df=10, loc=0.0 and scale=0.5
  print*, fsml_chi2_pdf(5.1_wp, df=10.0_wp, loc=0.0_wp, scale=0.5_wp)
  ! 0.17185714984072062

  ! chi squared cdf with x=11.5, df=10, loc=0.0 and scale=1.0
  print*, fsml_chi2_cdf(11.5_wp, df=10.0_wp, loc=0.0_wp, scale=1.0_wp)
  ! 0.68008856946173257

  ! chi squared ppf with p=0.2, df=10, loc=2.0 and scale=1.2
  print*, fsml_chi2_ppf(0.2_wp, df=10.0_wp, loc=2.0_wp, scale=1.2_wp)
  ! 9.4148951072402269

  print*

  ! ---- F Distribution

  print*, "> F distribution"

  ! f distribution pdf with x=2.0, d1=5.0, d2=2.0, loc=0.5 and scale=1.0
  print*, fsml_f_pdf(2.0_wp, d1=5.0_wp, d2=2.0_wp, loc=0.5_wp, scale=1.0_wp)
  ! 0.19431184938882604

  ! f distribution pdf with x=1.1, d1=5.0, d2=10, loc=0.0 and scale=0.5
  print*, fsml_f_pdf(1.1_wp, d1=5.0_wp, d2=10.0_wp, loc=0.0_wp, scale=0.5_wp)
  ! 0.25925652075006661

  ! f distribution cdf with x=11.5, d1=20, d2=10, loc=0.0 and scale=1.0
  print*, fsml_f_cdf(11.5_wp, d1=20.0_wp, d2=10.0_wp, loc=0.0_wp, scale=1.0_wp, tail="left")
  ! 0.99981682497307667

  ! f distribution ppf with p=0.2, d1=10, d2=20, loc=2.0 and scale=1.2
  print*, fsml_f_ppf(0.2_wp, d1=10.0_wp, d2=20.0_wp, loc=0.0_wp, scale=1.2_wp)
  ! 0.71332945788242341

  print*

  ! ---- Generalised Pareto Distribution

  print*, "> generalised pareto distribution"

  ! GPD pdf with x=1.1, xi=1.2, mu=0.0 and sigma=1.0
  print*, fsml_gpd_pdf(1.1_wp, xi=1.2_wp, mu=0.0_wp, sigma=1.0_wp)
  ! 0.21376603130006952

  ! GPD pdf with x=1.9, xi=0.2, mu=0.0 and sigma=1.2
  print*, fsml_gpd_pdf(1.9_wp, xi=0.2_wp, mu=0.0_wp, sigma=1.2_wp)
  ! 0.15994243683480086

  ! GPD cdf with x=2.1, xi=2.7, mu=1.2 and sigma=1.0 (standard left tail)
  print*, fsml_gpd_cdf(2.1_wp, xi=2.7_wp, mu=1.2_wp, sigma=1.0_wp, tail="left")
  ! 0.36650539816689109

  ! GPD ppf with p=0.2, xi=0.7, mu=1.0 and sigma=1.0
  print*, fsml_gpd_ppf(0.2_wp, xi=0.7_wp, mu=1.0_wp, sigma=1.0_wp)
  ! 1.2415150853975381

  print*

  ! ---- Logistic Distribution

  print*, "> logistic distribution"

  ! Logistic pdf with x=1.0, mu=0.0 and scale=1.0
  print*, fsml_logistic_pdf(1.0_wp, mu=0.0_wp, scale=1.0_wp)
  ! 0.19661193324148185

  ! Logistic pdf with x=-2.0, mu=1.0 and scale=1.0
  print*, fsml_logistic_pdf(-2.0_wp, mu=-1.0_wp, scale=1.0_wp)
  ! 0.19661193324148185

  ! Logistic cdf with x=2.1, mu=0.2 and scale=1.0 (standard left tail)
  print*, fsml_logistic_cdf(2.1_wp, mu=0.2_wp, scale=1.0_wp, tail="left")
  ! 0.86989152563700212

  ! Logistic ppf with p=0.95, mu=0.0 and scale=1.0
  print*, fsml_logistic_ppf(0.95_wp, mu=0.0_wp, scale=1.0_wp)
  ! 2.9444389791664394

  print*

  ! ---- Log-Logistic Distribution

  print*, "> log-logistic distribution"

  ! Log-Logistic pdf with x=1.1, and standard alpha(1.0), beta(1.0) and loc(0.0)
  print*, fsml_llogistic_pdf(1.1_wp, alpha=1.0_wp, beta=1.0_wp, loc=0.0_wp)
  ! 0.22675736961451246

  ! Log-Logistic pdf with x=1.9, alpha=1.2 and beta=1.5
  print*, fsml_llogistic_pdf(1.9_wp, alpha=1.2_wp, beta=1.5_wp, loc=0.0_wp)
  ! 0.14060604688659648

  ! Log-Logistic cdf with x=2.1, alpha=0.8 and beta=1.0 (standard left tail)
  print*, fsml_llogistic_cdf(2.1_wp, alpha=0.8_wp, beta=1.0_wp, loc=0.0_wp, tail="left")
  ! 0.71655190780783662

  ! Log-Logistic ppf with p=0.25, alpha=0.4 and beta=1.1
  print*, fsml_llogistic_ppf(0.25_wp, alpha=0.4_wp, beta=1.1_wp, loc=0.0_wp)
  ! 0.67065838984142079

  print*

  ! ---- Multivariate Normal Distribution

  print*, "> multivariate normal distribution"

  ! Multivariate normal pdf with x=[0,0], and standard mu=[0,0] and sigma=I
  print*, fsml_mvnorm_pdf([0.0_wp, 0.0_wp])
  ! 0.15915494309189535

  ! Multivariate normal pdf with x=[2,2], mu=[1,-1] and sigma=diag(4,9)
  print*, fsml_mvnorm_pdf([2.0_wp, 2.0_wp], &
                          mu=[1.0_wp, -1.0_wp], &
                          sigma=reshape([4.0_wp, 0.0_wp, 0.0_wp, 9.0_wp], [2,2]))
  ! 1.4198250365871079E-002

  ! Multivariate normal cdf with x=[0,0], and standard mu=[0,0] and sigma=I
  print*, fsml_mvnorm_cdf([0.0_wp, 0.0_wp])
  ! 0.25000000000000000

  ! Multivariate normal cdf with x=[1,1], mu=[0,0] and sigma=I
  print*, fsml_mvnorm_cdf([1.0_wp, 1.0_wp], &
                          mu=[0.0_wp, 0.0_wp], &
                          sigma=reshape([1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], [2,2]))
  ! 0.70786098173662027

  print*

end program example_dst
