# p-value from variance test simulation

Generates one or more sets of continuous data group-level data to
perform a variance test, and return a p-value. One-sample tests use
[`varTest`](https://alexkowa.github.io/EnvStats/reference/varTest.html).
Multi-sample tests use
[`var.test`](https://rdrr.io/r/stats/var.test.html) (F-test),
[`varGroupTest`](https://alexkowa.github.io/EnvStats/reference/varGroupTest.html)
(Levene or Bartlett), or
[`fligner.test`](https://rdrr.io/r/stats/fligner.test.html), depending
on `test`.

## Usage

``` r
p_var.test(
  n,
  vars,
  n.ratios = rep(1, length(vars)),
  sigma2 = 1,
  alternative = "two.sided",
  test = NULL,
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
  commonly, `'two.sided', 'greater', 'less'`). One-sided tests are only
  available for the two-sample `test = 'F'`

- test:

  type of test to use in multi-sample applications. Can be `'F'`
  (two-sample only, via
  [`var.test`](https://rdrr.io/r/stats/var.test.html)), `'Levene'`,
  `'Bartlett'`, or `'Fligner'`. Default (`NULL`) uses `'F'` for
  two-sample tests and `'Levene'` for three or more groups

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
#> [1] 0.9968296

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
#> Estimated Parameter(s):          variance = 8.258414
#> 
#> Data:                            dat$DV
#> 
#> Test Statistic:                  Chi-Squared = 90.84256
#> 
#> Test Statistic Parameter:        df = 99
#> 
#> P-value:                         0.583194
#> 
#> 95% Confidence Interval:         LCL =  6.366379
#>                                  UCL = 11.144642
#> 

# two sample (F-test by default)
p_var.test(100, vars=c(10, 12))
#> [1] 0.8742737
p_var.test(100, vars=c(10, 12), test = 'Levene')
#> [1] 0.4842515

# three sample
p_var.test(100, vars=c(10, 9, 11))
#> [1] 0.00934383
p_var.test(100, vars=c(10, 9, 11), test = 'Fligner')
#> [1] 0.4660139
p_var.test(100, vars=c(10, 9, 11), test = 'Bartlett')
#> [1] 0.2138202

# \donttest{
  # power to detect three-group variance differences
  p_var.test(n=100, vars=c(10,9,11)) |> Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 3
#>       n sig.level power
#>   <dbl>     <dbl> <lgl>
#> 1   100      0.05 NA   
#> 
#> Estimate of power: 0.123
#> 95% Confidence Interval: [0.116, 0.129]
#> Execution time (H:M:S): 00:00:20

  # sample size per group to achieve 80% power
  p_var.test(n=interval(100, 2000), vars=c(10,9,11)) |> Spower(power=.80)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 3
#>       n sig.level power
#>   <dbl>     <dbl> <dbl>
#> 1    NA      0.05   0.8
#> 
#> Estimate of n: 1084.5
#> 95% Confidence Interval: [1068.1, 1107.3]
#> Execution time (H:M:S): 00:01:32
# }
```
