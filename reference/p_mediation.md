# p-value from three-variable mediation analysis simulation

Simple 3-variable mediation analysis simulation to test the hypothesis
that X -\> Y is mediated by the relationship X -\> M -\> Y. Currently, M
and Y are assumed to be continuous variables with Gaussian errors, while
X may be continuous or dichotomous.

## Usage

``` r
p_mediation(
  n,
  a,
  b,
  cprime,
  dichotomous.X = FALSE,
  method = "wald",
  sd.X = 1,
  sd.Y = 1,
  sd.M = 1,
  R = 1000,
  gen_fun = gen_mediation,
  return_analysis = FALSE,
  ...
)

gen_mediation(
  n,
  a,
  b,
  cprime,
  dichotomous.X = FALSE,
  sd.X = 1,
  sd.Y = 1,
  sd.M = 1,
  ...
)
```

## Arguments

- n:

  total sample size unless `dichotomous.X = TRUE`, in which the value
  represents the size per group

- a:

  regression coefficient for the path X -\> M

- b:

  regression coefficient for the path M -\> Y

- cprime:

  partial regression coefficient for the path X -\> Y

- dichotomous.X:

  logical; should the X variable be generated as though it were
  dichotomous? If TRUE then `n` represents the sample size per group

- method:

  type of inferential method to use for the indirect effect `a*b`.
  Default `'wald'` uses the Wald (a.k.a., Sobel) test. Alternatively,
  `'boot'` uses a nonparametric percentile bootstrap of the two
  regressions, while `'MC'` uses the Monte Carlo method, drawing `a` and
  `b` from their asymptotic sampling distribution. For both, the
  returned p-value is `2 * min(P(ab <= 0), P(ab >= 0))` over the `R`
  draws, so `p < sig.level` when the percentile `1 - sig.level`
  confidence interval excludes 0. These methods are more powerful than
  the Wald test, but `'boot'` in particular is much slower. All three
  methods use the two regressions implied by the model, which give the
  same estimates and Wald test as
  [`sem`](https://rdrr.io/pkg/lavaan/man/sem.html)

- sd.X:

  standard deviation for X

- sd.Y:

  standard deviation for Y

- sd.M:

  standard deviation for M

- R:

  number of bootstrap or Monte Carlo draws when `method = 'boot'` or
  `'MC'`. Ignored when `method = 'wald'`

- gen_fun:

  function used to generate the required data. Object returned must be a
  `data.frame` with the columns `"X"`, `"M"`, and `"Y"`. Default uses
  `gen_mediation` to generate conditionally Gaussian distributed
  samples. User defined version of this function must include the
  argument `...`

- return_analysis:

  logical; return the analysis object for further extraction and
  customization? Returns the model fitted with
  [`sem`](https://rdrr.io/pkg/lavaan/man/sem.html)

- ...:

  additional arguments to be passed to `gen_fun`. Not used unless a
  customized `gen_fun` is defined

## Value

a single p-value

## See also

`gen_mediation`

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# joint test H0: a*b = 0
p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39)
#> [1] 1.926706e-05
p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, dichotomous.X=TRUE)
#> [1] 1.004469e-11

# Monte Carlo and bootstrap tests of a*b
p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, method='MC')
#> [1] 0
p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, method='boot')
#> [1] 0

# return analysis model
p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, return_analysis=TRUE)
#> lavaan 0.7-4 ended normally after 1 iteration
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                         5
#> 
#>   Number of observations                            50
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 0.000
#>   Degrees of freedom                                 0
#>                                                       
#>   Browne's residual (NT model-based) test             
#>   Test statistic                                 0.000
#>   Degrees of freedom                                 0

# data generation properties
N <- 1000
dat <- gen_mediation(n = N, a = .8, b = -.7, cprime = .2,
           sd.X = 2, sd.Y = 3, sd.M = 2)
descript(dat) # specific SDs
#> # A tibble: 3 × 11
#>   VARIABLE     n    mean    trim   median    sd   IQR     skew     kurt   min
#>   <fct>    <dbl>   <dbl>   <dbl>    <dbl> <dbl> <dbl>    <dbl>    <dbl> <dbl>
#> 1 X         1000  0.0783  0.0776  0.00385  2.00  2.61 -0.00568 -0.0678  -5.92
#> 2 M         1000  0.0376  0.0292  0.0233   1.97  2.67  0.0392  -0.0377  -6.23
#> 3 Y         1000 -0.0702 -0.0666 -0.0835   3.06  3.95 -0.00801 -0.00169 -9.67
#> # ℹ 1 more variable: max <dbl>

# two-step regression-based estimates (not used)
lm(M ~ X, data=dat) |> coef()       # a
#> (Intercept)           X 
#> -0.02427328  0.79035384 
lm(Y ~ M + X, data=dat) |> coef()   # b and cprime
#> (Intercept)           M           X 
#> -0.06439434 -0.82009905  0.31985269 
lm(Y ~ X, data=dat) |> coef()       # c = cprime + a*b
#> (Intercept)           X 
#> -0.04448784 -0.32831574 

# same properties, but dichotomous X variable
dat <- gen_mediation(n = N, a = .8, b = -.7, cprime = .2,
           sd.X = 2, sd.Y = 3, sd.M = 2, dichotomous.X = TRUE)
descript(dat) # specific SDs
#> # A tibble: 3 × 11
#>   VARIABLE     n   mean   trim median    sd   IQR    skew   kurt    min   max
#>   <fct>    <dbl>  <dbl>  <dbl>  <dbl> <dbl> <dbl>   <dbl>  <dbl>  <dbl> <dbl>
#> 1 X         2000  2      2      2      2.00  4     0      -2.00    0     4   
#> 2 M         2000  1.59   1.59   1.59   2.01  3.26 -0.0134 -0.811  -4.05  6.71
#> 3 Y         2000 -0.803 -0.789 -0.782  3.00  3.99 -0.0657  0.123 -12.8  10.3 

# two-step regression-based estimates (not used)
lm(M ~ X, data=dat) |> coef()       # a
#> (Intercept)           X 
#> -0.02600658  0.80797110 
lm(Y ~ M + X, data=dat) |> coef()   # b and cprime
#> (Intercept)           M           X 
#> -0.07958117 -0.77648395  0.25537271 
lm(Y ~ X, data=dat) |> coef()       # c = cprime + a*b
#> (Intercept)           X 
#> -0.05938748 -0.37200388 

# \donttest{

  # power to detect mediation
  p_mediation(n=50, a=sqrt(.35), b=sqrt(.35), cprime=.39) |>
    Spower(parallel=TRUE, ncores=2, replications=1000)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 6
#>       n       a       b cprime sig.level power
#>   <dbl>   <dbl>   <dbl>  <dbl>     <dbl> <lgl>
#> 1    50 0.59161 0.59161   0.39      0.05 NA   
#> 
#> Estimate of power: 0.995
#> 95% Confidence Interval: [0.988, 0.998]
#> Execution time (H:M:S): 00:00:01

  # sample size estimate for .95 power
  p_mediation(n=interval(50,200), a=sqrt(.35), b=sqrt(.35), cprime=.39) |>
    Spower(power=.95, parallel=TRUE, ncores=2)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 6
#>       n       a       b cprime sig.level power
#>   <dbl>   <dbl>   <dbl>  <dbl>     <dbl> <dbl>
#> 1    NA 0.59161 0.59161   0.39      0.05  0.95
#> 
#> Estimate of n: 53.8
#> 95% Confidence Interval: [51.9, NA]
#> Execution time (H:M:S): 00:00:55

# }
```
