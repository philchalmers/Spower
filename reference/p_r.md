# p-value from correlation simulation

Generates correlated X-Y data and returns a p-value to assess the null
of no correlation in the population. The X-Y data are generated assuming
a bivariate normal distribution.

## Usage

``` r
p_r(
  n,
  r,
  rho = 0,
  method = "pearson",
  alternative = "two.sided",
  gen_fun = gen_r,
  return_analysis = FALSE,
  ...
)

gen_r(n, r, means = c(0, 0), ...)
```

## Arguments

- n:

  sample size

- r:

  correlation

- rho:

  population coefficient to test against, expressed on the scale of
  `method` (i.e., Pearson's \\\rho\\, Spearman's \\\rho_s\\, or
  Kendall's \\\tau\\). When non-zero a Fisher's z-transformation test is
  used (respecting `alternative`), with \\Var(z) = 1/(n-3)\\ for
  Pearson, \\1.06/(n-3)\\ for Spearman, and \\0.437/(n-4)\\ for Kendall
  (Fieller, Hartley, and Pearson, 1957). Note that the default `gen_fun`
  generates bivariate normal data with Pearson correlation `r`, for
  which the population rank correlations are \\\rho_s =
  (6/\pi)\arcsin(r/2)\\ and \\\tau = (2/\pi)\arcsin(r)\\

- method:

  method to use to compute the correlation (see
  [`cor.test`](https://rdrr.io/r/stats/cor.test.html))

- alternative:

  character vector passed to `alternative` analysis function (most
  commonly, `'two.sided', 'greater', 'less'`)

- gen_fun:

  function used to generate the required dependent bivariate data.
  Object returned must be a `matrix` with two columns and `n` rows.
  Default uses `gen_r` to generate conditionally dependent data from a
  bivariate normal distribution. User defined version of this function
  must include the argument `...`

- return_analysis:

  logical; return the analysis object for further extraction and
  customization? Note that if `rho != 0` the `p.value` and related
  element will be replaced with internally computed approximation
  versions

- ...:

  additional arguments to be passed to `gen_fun`. Not used unless a
  customized `gen_fun` is defined

- means:

  mean vector for data generation, of length 2. Defaults to `c(0,0)`

## Value

a single p-value

## References

Fieller, E. C., Hartley, H. O., & Pearson, E. S. (1957). Tests for rank
correlation coefficients. I. *Biometrika, 44*(3/4), 470-481.

## See also

`gen_r`

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# 50 observations, .5 correlation
p_r(50, r=.5)
#> [1] 2.028323e-07
p_r(50, r=.5, method = 'spearman')
#> [1] 4.253664e-07

# test against constant other than rho = .6
p_r(50, .5, rho=.60)
#>        cor 
#> 0.01204449 

# rank-based tests against non-zero null (rho on the Kendall tau scale)
p_r(50, .5, rho=.30, method='kendall')
#>       tau 
#> 0.2146323 

# return analysis model
p_r(50, .5, return_analysis=TRUE)
#> 
#>  Pearson's product-moment correlation
#> 
#> data:  x and y
#> t = 2.5076, df = 48, p-value = 0.01559
#> alternative hypothesis: true correlation is not equal to 0
#> 95 percent confidence interval:
#>  0.06847022 0.56514311
#> sample estimates:
#>       cor 
#> 0.3403317 
#> 
p_r(50, .5, rho=.60, return_analysis=TRUE)
#> 
#>  Pearson's product-moment correlation
#> 
#> data:  x and y
#> t = -1.8828, df = Inf, p-value = 0.05972
#> alternative hypothesis: true correlation is not equal to 0.6
#> 95 percent confidence interval:
#>  0.1318451 0.6071515
#> sample estimates:
#>       cor 
#> 0.3956721 
#> 

# \donttest{
    # compare simulated results to pwr package

    pwr::pwr.r.test(r=0.3, n=50)
#> 
#>      approximate correlation power calculation (arctangh transformation) 
#> 
#>               n = 50
#>               r = 0.3
#>       sig.level = 0.05
#>           power = 0.5715558
#>     alternative = two.sided
#> 
    p_r(n=50, r=0.3) |> Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     r sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1    50   0.3      0.05 NA   
#> 
#> Estimate of power: 0.569
#> 95% Confidence Interval: [0.559, 0.578]
#> Execution time (H:M:S): 00:00:03

    pwr::pwr.r.test(r=0.3, power=0.80)
#> 
#>      approximate correlation power calculation (arctangh transformation) 
#> 
#>               n = 84.07364
#>               r = 0.3
#>       sig.level = 0.05
#>           power = 0.8
#>     alternative = two.sided
#> 
    p_r(n=interval(10, 200), r=0.3) |> Spower(power=.80)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     r sig.level power
#>   <dbl> <dbl>     <dbl> <dbl>
#> 1    NA   0.3      0.05   0.8
#> 
#> Estimate of n: 83.0
#> 95% Confidence Interval: [82.3, 83.7]
#> Execution time (H:M:S): 00:00:22

    pwr::pwr.r.test(r=0.1, power=0.80)
#> 
#>      approximate correlation power calculation (arctangh transformation) 
#> 
#>               n = 781.7516
#>               r = 0.1
#>       sig.level = 0.05
#>           power = 0.8
#>     alternative = two.sided
#> 
    p_r(n=interval(200, 1000), r=0.1) |> Spower(power=.80)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     r sig.level power
#>   <dbl> <dbl>     <dbl> <dbl>
#> 1    NA   0.1      0.05   0.8
#> 
#> Estimate of n: 784.5
#> 95% Confidence Interval: [770.1, 802.7]
#> Execution time (H:M:S): 00:00:22

# }
```
