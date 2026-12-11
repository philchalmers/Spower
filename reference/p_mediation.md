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
  the Wald test, but `'boot'` in particular is much slower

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
  customization?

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
#> [1] 2.157533e-06
p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, dichotomous.X=TRUE)
#> [1] 2.635897e-07

# Monte Carlo and bootstrap tests of a*b
p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, method='MC')
#> [1] 0
p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, method='boot')
#> [1] 0.014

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
#>   VARIABLE     n    mean    trim  median    sd   IQR    skew    kurt   min   max
#>   <fct>    <dbl>   <dbl>   <dbl>   <dbl> <dbl> <dbl>   <dbl>   <dbl> <dbl> <dbl>
#> 1 X         1000 -0.0248 -0.0424 -0.0556  2.02  2.77  0.0748 0.00401 -6.46  6.53
#> 2 M         1000 -0.0582 -0.0584 -0.0328  2.04  2.71 -0.0166 0.0602  -6.92  6.10
#> 3 Y         1000  0.110   0.133   0.183   3.09  4.10 -0.0497 0.0114  -9.91 10.4 

# two-step regression-based estimates (not used)
lm(M ~ X, data=dat) |> coef()       # a
#> (Intercept)           X 
#> -0.03790387  0.81855162 
lm(Y ~ M + X, data=dat) |> coef()   # b and cprime
#> (Intercept)           M           X 
#>  0.07408481 -0.67929154  0.14378532 
lm(Y ~ X, data=dat) |> coef()       # c = cprime + a*b
#> (Intercept)           X 
#>  0.09983259 -0.41224987 

# same properties, but dichotomous X variable
dat <- gen_mediation(n = N, a = .8, b = -.7, cprime = .2,
           sd.X = 2, sd.Y = 3, sd.M = 2, dichotomous.X = TRUE)
descript(dat) # specific SDs
#> # A tibble: 3 × 11
#>   VARIABLE     n   mean   trim median    sd   IQR   skew   kurt   min   max
#>   <fct>    <dbl>  <dbl>  <dbl>  <dbl> <dbl> <dbl>  <dbl>  <dbl> <dbl> <dbl>
#> 1 X         2000  2      2      2      2.00  4    0      -2.00   0     4   
#> 2 M         2000  1.57   1.57   1.57   2.01  3.31 0.0192 -0.792 -4.15  7.68
#> 3 Y         2000 -0.676 -0.694 -0.653  3.07  4.15 0.0545 -0.158 -9.93  9.61

# two-step regression-based estimates (not used)
lm(M ~ X, data=dat) |> coef()       # a
#> (Intercept)           X 
#> -0.04909035  0.81122933 
lm(Y ~ M + X, data=dat) |> coef()   # b and cprime
#> (Intercept)           M           X 
#>   0.1029534  -0.6811369   0.1465922 
lm(Y ~ X, data=dat) |> coef()       # c = cprime + a*b
#> (Intercept)           X 
#>   0.1363907  -0.4059660 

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
#> Estimate of power: 0.998
#> 95% Confidence Interval: [0.995, 1.000]
#> Execution time (H:M:S): 00:00:25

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
#> Estimate of n: 57.6
#> 95% Confidence Interval: [NA, NA]
#> Execution time (H:M:S): 00:23:53

# }
```
