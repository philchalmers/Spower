# p-value from global linear regression model simulation

p-values associated with linear regression model using fixed/random
independent variables. Focus is on the omnibus behavior of the R^2
statistic.

## Usage

``` r
p_lm.R2(
  n,
  R2,
  k,
  R2_0 = 0,
  k.R2_0 = 0,
  R2.resid = 1 - R2,
  fixed = TRUE,
  gen_fun = gen_lm.R2,
  return_analysis = FALSE,
  ...
)

gen_lm.R2(
  n,
  k,
  R2,
  R2_0 = 0,
  k.R2_0 = 0,
  R2.resid = 1 - R2,
  fixed.X = TRUE,
  ...
)
```

## Arguments

- n:

  sample size

- R2:

  R-squared effect size

- k:

  number of IVs

- R2_0:

  null hypothesis for R-squared

- k.R2_0:

  number of IVs associated with the null hypothesis model. Must be at
  least 1 when `R2_0 > 0` and less than `k`. Only used when
  `fixed = TRUE`

- R2.resid:

  residual R-squared value, typically used when comparing nested models
  when fit sequentially (e.g., comparing model A vs B when model
  involves the structure A -\> B -\> C). Only used when `fixed = TRUE`

- fixed:

  logical; if FALSE then the data are random generated according to a
  joint multivariate normal distribution. In this case `R2_0` must be 0,
  and `k.R2_0`, `R2.resid`, `gen_fun`, and `...` are not supported

- gen_fun:

  function used to generate the required data when `fixed = TRUE`.
  Object returned must be a `data.frame` with the dependent variable `y`
  in the first column followed by the `k` IVs. Default uses `gen_lm.R2`.
  User defined version of this function must include the argument `...`

- return_analysis:

  logical; return the analysis object for further extraction and
  customization? Returns the full `lm` model

- ...:

  additional arguments to be passed to `gen_fun` (e.g.,
  `fixed.X = FALSE` for `gen_lm.R2`)

- fixed.X:

  logical; should the design matrix be fixed (default)? The fixed design
  is based on a balanced two-level factorial, adjusted so that the IVs
  are uncorrelated with mean 0 and variance 1 (using `n` in the
  denominator). This ensures that the noncentrality parameter is exactly
  `n * (R2 - R2_0) / R2.resid`. If `FALSE` rows of the factorial design
  are resampled with replacement for each data set

## Value

a single p-value

## See also

[`p_glm`](https://philchalmers.github.io/Spower/reference/p_glm.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# 5 fixed IVs, R^2 = .1, sample size of 95
p_lm.R2(n=95, R2=.1, k=5)
#> [1] 0.0006534449

# random model
p_lm.R2(n=95, R2=.1, k=5, fixed=FALSE)
#> [1] 6.354751e-06

# return analysis model
p_lm.R2(n=95, R2=.1, k=5, return_analysis=TRUE)
#> 
#> Call:
#> lm(formula = y ~ ., data = df)
#> 
#> Coefficients:
#> (Intercept)           X1           X2           X3           X4           X5  
#>    -0.13788      0.25711     -0.12940     -0.01246      0.06777     -0.11106  
#> 

# nested test, H0: R2 = .3 for the model with 1 IV
p_lm.R2(n=100, R2=.4, R2_0=.3, k=5, k.R2_0=1)
#> [1] 6.215593e-06
```
