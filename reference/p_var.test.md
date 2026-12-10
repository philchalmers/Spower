# p-value from variance test simulation

Generates one or more sets of continuous data group-level data to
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

  sample size per group. Unequal group sizes may be specified via
  `n.ratios`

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
  `'Levene'` (default), `'Bartlett'`, or `'Fligner'`. For two-sample
  tests [`var.test`](https://rdrr.io/r/stats/var.test.html) is used
  unless `test = 'Fligner'`

- correct:

  logical; use correction when `test = 'Bartlett'`?

- gen_fun:

  function used to generate the required data. Object returned must be a
  `data.frame` with the column `"DV"` and, for multi-sample tests, the
  column `"group"`. Default uses `gen_var.test`. User defined version of
  this function must include the argument `...`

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
#> [1] 0.8444204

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
#> Estimated Parameter(s):          variance = 11.07728
#> 
#> Data:                            dat$DV
#> 
#> Test Statistic:                  Chi-Squared = 121.8501
#> 
#> Test Statistic Parameter:        df = 99
#> 
#> P-value:                         0.1187545
#> 
#> 95% Confidence Interval:         LCL =  8.539433
#>                                  UCL = 14.948676
#> 

# three sample
p_var.test(100, vars=c(10, 9, 11))
#> [1] 0.961834
p_var.test(100, vars=c(10, 9, 11), test = 'Fligner')
#> [1] 0.9763806
p_var.test(100, vars=c(10, 9, 11), test = 'Bartlett')
#>     Chisq 
#> 0.7944647 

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
#> Estimate of power: 0.118
#> 95% Confidence Interval: [0.112, 0.125]
#> Execution time (H:M:S): 00:00:18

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
#> Estimate of n: 1103.8
#> 95% Confidence Interval: [1089.4, 1117.0]
#> Execution time (H:M:S): 00:01:33
# }
```
