# p-value from tetrachoric/polychoric or polyserial

Generates correlated X-Y data and returns a p-value to assess the null
of no correlation in the population. The X-Y data are generated assuming
a multivariate normal distribution and subsequently discretized for one
or both of the variables.

## Usage

``` r
p_r.cat(
  n,
  r,
  tauX,
  rho = 0,
  tauY = NULL,
  ML = TRUE,
  alternative = "two.sided",
  score = FALSE,
  SE.H0 = NULL,
  score.R = 500,
  gen_fun = gen_r,
  return_analysis = FALSE,
  ...
)

SE_r.cat(
  n,
  rho,
  tauX,
  tauY = NULL,
  ML = TRUE,
  R = 500,
  gen_fun = gen_r,
  seed = 1234,
  cache = TRUE,
  ...
)
```

## Arguments

- n:

  sample size

- r:

  correlation prior to the discretization (recovered via the
  polyserial/polychoric estimates)

- tauX:

  intercept parameters used for discretizing the X variable

- rho:

  population coefficient to test against

- tauY:

  intercept parameters used for discretizing the Y variable. If missing
  a polyserial correlation will be estimated, otherwise a
  tetrachoric/polychoric correlation will be estimated

- ML:

  logical; use maximum-likelihood estimation?

- alternative:

  character vector passed to `alternative` analysis function (most
  commonly, `'two.sided', 'greater', 'less'`)

- score:

  logical; should the SE be based at the null hypothesis (score test) or
  the ML estimate (Wald test)? The former is the canonical form for a
  priori power analyses. When `TRUE` the null SE is obtained by
  simulation (see `SE.H0` and `SE_r.cat`)

- SE.H0:

  (optional) standard error of the estimated correlation under the null
  hypothesis, used when `score = TRUE`. If `NULL` (default) it is
  computed by `SE_r.cat` as the standard deviation of `score.R`
  estimates generated at `r = rho`, using a fixed internal seed so that
  the caller's random number stream is unaffected and the value is
  identical across calls. The result is cached within the R session (per
  worker when running in parallel) and keyed on the generating
  arguments, so the simulation is performed only once per design
  condition

- score.R:

  number of replications used to estimate `SE.H0` when it is not
  supplied

- gen_fun:

  function used to generate the required continuous bivariate data
  (prior to truncation). Object returned must be a `matrix` with two
  columns. Default uses
  [`gen_r`](https://philchalmers.github.io/Spower/reference/p_r.md) to
  generate conditionally dependent data from a bivariate normal
  distribution. User defined version of this function must include the
  argument `...`

- return_analysis:

  logical; return the analysis object for further extraction and
  customization?

- ...:

  additional arguments to be passed to `gen_fun`. Not used unless a
  customized `gen_fun` is defined

- R:

  number of replications used to compute the standard deviation of the
  estimates under the null hypothesis

- seed:

  seed used for the null-hypothesis simulation. The caller's random
  number state is restored afterwards

- cache:

  logical; store/reuse the result within the current R session?

## Value

a single p-value

## See also

[`gen_r`](https://philchalmers.github.io/Spower/reference/p_r.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# 100 observations, .5 correlation, tetrachoric estimate
p_r.cat(100, r=.5, tauX=0, tauY=1)
#> [1] 2.82707e-09

# return analysis model
p_r.cat(100, r=.5, tauX=0, tauY=1, return_analysis=TRUE)
#> 
#> Polychoric Correlation, ML est. = 0.2104 (0.1905)
#> 
#>   Row Threshold
#>   Threshold Std.Err.
#>        1.08   0.1559
#> 
#> 
#>   Column Threshold
#>   Threshold Std.Err.
#>    -0.02507   0.1253

# polyserial estimate (Y continuous)
p_r.cat(50, r=.5, tauX=0)
#> [1] 0.0004682718

# \donttest{

# score test (null SE simulated once, then cached)
p_r.cat(100, r=.5, tauX=0, tauY=1, score=TRUE)
#> [1] 0.001160598

# null SE computed explicitly and supplied
SE0 <- SE_r.cat(100, rho=0, tauX=0, tauY=1)
p_r.cat(100, r=.5, tauX=0, tauY=1, score=TRUE, SE.H0=SE0)
#> [1] 0.0006242181

# }
```
