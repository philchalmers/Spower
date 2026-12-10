# p-value from variance test simulation

Generates one or or more sets of continuous data group-level data to
perform a variance test, and return a p-value. When two-samples are
investigated the [`var.test`](https://rdrr.io/r/stats/var.test.html)
function will be used, otherwise functions from the `EnvStats` package
will be used.

## Usage

``` r
p_var.test(
  n,
  vars,
  n.ratios = rep(1, length(vars)),
  sigma2 = 1,
  alternative = "two.sided",
  test = "Levene",
  correct = TRUE,
  gen_fun = gen_var.test,
  return_analysis = FALSE,
  ...
)

gen_var.test(n, vars, n.ratios = rep(1, length(vars)), ...)
```

## Arguments

- n:

  sample size per group, assumed equal across groups

- vars:

  a vector of variances to use for each group; length of 1 for
  one-sample tests

- n.ratios:

  allocation ratios reflecting the sample size ratios. Default of 1 sets
  the groups to be the same size (n \* n.ratio)

- sigma2:

  population variance to test against in one-sample test

- alternative:

  character vector passed to `alternative` analysis function (most
  commonly, `'two.sided', 'greater', 'less'`)

- test:

  type of test to use in multi-sample applications. Can be either
  `'Levene'` (default), `'Bartlett'`, or `'Fligner'`

- correct:

  logical; use correction when `test = 'Bartlett'`?

- gen_fun:

  function used to generate the required discrete data. Object returned
  must be a `matrix` with k rows and k columns of counts. Default uses
  `gen_var.test`. User defined version of this function must include the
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

`gen_var.test`

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# one sample
p_var.test(100, vars=10, sigma2=9)
#> [1] 0.0007168005

# return analysis object
p_var.test(100, vars=10, sigma2=9, return_analysis = TRUE)
#> 
#> Results of Hypothesis Test
#> --------------------------
#> 
#> Null Hypothesis:                 variance = 9
#> 
#> Alternative Hypothesis:          True variance is not equal to 9
#> 
#> Test Name:                       Chi-Squared Test on Variance
#> 
#> Estimated Parameter(s):          variance = 10.27717
#> 
#> Data:                            dat$DV
#> 
#> Test Statistic:                  Chi-Squared = 113.0489
#> 
#> Test Statistic Parameter:        df = 99
#> 
#> P-value:                         0.3165318
#> 
#> 95% Confidence Interval:         LCL =  7.922632
#>                                  UCL = 13.868936
#> 

# three sample
p_var.test(100, vars=c(10, 9, 11))
#> [1] 0.3037852
p_var.test(100, vars=c(10, 9, 11), test = 'Fligner')
#> [1] 0.6018871
p_var.test(100, vars=c(10, 9, 11), test = 'Bartlett')
#>     Chisq 
#> 0.3542657 

# \donttest{
  # power to detect three-group variance differences
  p_var.test(n=100, vars=c(10,9,11)) |> Spower()
#> Warning: number of items to replace is not a multiple of replacement length
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n  vars sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1   100    10      0.05 NA   
#> 
#> Estimate of power: 0.124
#> 95% Confidence Interval: [0.117, 0.130]
#> Execution time (H:M:S): 00:00:31

  # sample size per group to achieve 80% power
  p_var.test(n=interval(100, 2000), vars=c(10,9,11)) |> Spower(power=.80)
#> Warning: number of items to replace is not a multiple of replacement length
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n  vars sig.level power
#>   <dbl> <dbl>     <dbl> <dbl>
#> 1    NA    10      0.05   0.8
#> 
#> Estimate of n: 1084.9
#> 95% Confidence Interval: [1076.4, 1093.3]
#> Execution time (H:M:S): 00:02:36
# }
```
