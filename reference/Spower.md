# Simulation-based Power Analyses

General purpose function that provides power-focused estimates for a
priori, prospective/post-hoc, compromise, sensitivity, and criterion
power analysis. Function provides a general wrapper to the `SimDesign`
package's
[`runSimulation`](http://philchalmers.github.io/SimDesign/reference/runSimulation.md)
and
[`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)
functions. As such, parallel processing is automatically supported,
along with progress bars, (predicted) confidence intervals for the
results estimates, safety checks, and more.

## Usage

``` r
Spower(
  ...,
  power = NA,
  sig.level = 0.05,
  interval,
  beta_alpha,
  sig.direction = "below",
  replications = 10000,
  integer,
  parallel = FALSE,
  cl = NULL,
  packages = NULL,
  ncores = parallelly::availableCores(omit = 1L),
  predCI = 0.95,
  predCI.tol = 0.01,
  verbose = interactive(),
  check.interval = FALSE,
  maxiter = 150,
  wait.time = NULL,
  lastSpower = NULL,
  select = NULL,
  control = list()
)

# S3 method for class 'Spower'
print(x, ...)

# S3 method for class 'Spower'
as.data.frame(x, ...)

interval(lower, upper, integer, check.interval = FALSE)
```

## Arguments

- ...:

  expression to use in the simulation that returns a `numeric` vector
  containing either the p-value (under the null hypothesis), the
  probability of the alternative hypothesis in the Bayesian setting,
  where the first numeric value in this vector is treated as the focus
  for all analyses other than prospective/post-hoc power. This
  corresponds to the `alpha` value used to flag samples as 'significant'
  when evaluating the null hypothesis (via p-values; \\P(D\|H_0)\\),
  where any returned p-value less than `sig.level` indicates
  significance. However, if `sig.direction = 'above'` then only values
  above `sig.level` are flagged as significant, which is useful in
  Bayesian posterior probability contexts that focus on the alternative
  hypothesis, \\P(H_1\|D)\\.

  Alternatively, a `logical` vector can be returned (e.g., when using
  confidence intervals (CIs) or evaluating regions of practical
  equivalence (ROPEs)), where the average of these TRUE/FALSE vector
  corresponds to the empirical power.

  Finally, a named `list` or `data.frame` can be returned instead if
  there is need for more general, heterogeneous objects, however a
  specific element to extract must be specified using the `select`
  argument to indicate which of the list elements are to be used in the
  power computations. All other elements from the simulation can,
  however, be extracted from the
  [`SimResults`](http://philchalmers.github.io/SimDesign/reference/SimResults.md)
  function.

- power:

  power level to use. If set to `NA` (default) then the empirical power
  will be estimated given the fixed `...` inputs (e.g., for
  prospective/post-hoc power analysis). For
  [`SpowerCurve`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md)
  and
  [`SpowerBatch`](https://philchalmers.github.io/Spower/reference/SpowerBatch.md)
  this can be a vector

- sig.level:

  alpha level to use (default is `.05`). If set to `NA` then the value
  will be estimated given the fixed `conditions` input (e.g., for
  criterion power analysis). Only used when the value returned from the
  experiment is a `numeric` (e.g., a p-value, or a posterior
  probability; see `sig.direction`).

  If the return of the supplied experiment is a `logical` then this
  argument will be entirely ignored. As such, arguments such as
  `conf.level` should be included in the simulation experiment
  definition itself to indicate the explicit inferential criteria, and
  so that this argument can be manipulated should the need arise.

- interval:

  required search interval to use when
  [`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)
  is called to perform stochastic root solving. Note that for compromise
  analyses, where the `sig.level` is set to `NA`, if not set explicitly
  then the interval will default to `c(0,1)`.

  Alternatively, though only for the function `Spower()`, the function
  `interval` can be used within the experiment function definition where
  the canonical `NA` placeholder is used. Arguments from `interval` will
  then be extracted and passed to `Spower` as usual. Note that this is
  not supported in `SpowerBatch` and `SpowerCurve` as multiple interval
  definitions are often required; hence, `NA` placeholders are always
  required in these wrapper functions

- beta_alpha:

  (optional) ratio to use in compromise analyses corresponding to the
  Type II errors (beta) over the Type I error (alpha). Ratios greater
  than \\q = \beta/\alpha = 1\\ indicate that Type I errors are worse
  than Type II, while ratios less than one the opposite. A ratio equal
  to 1 gives an equal trade-off between Type I and Type II errors

- sig.direction:

  a character vector that is either `'below'` (default) or `'above'` to
  indicate which direction relative to `sig.level` is considered
  significant. This is useful, for instance, when forming cutoffs for
  Bayesian posterior probabilities organized to show support for the
  hypothesis of interest (\\P(H_1\|D)\\). As an example, setting
  `sig.level = .95` with `sig.direction = 'above'` flags a sample as
  'significant' whenever the posterior probability is greater than .95.

- replications:

  number of replications to use when
  [`runSimulation`](http://philchalmers.github.io/SimDesign/reference/runSimulation.md)
  is required. Default is 10000, though set to 2500 for
  [`SpowerCurve`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md)

- integer:

  a logical value indicating whether the search iterations use integers
  or doubles.

  If missing, automatically set to `FALSE` if `interval` contains
  non-integer numbers or the range is less than 5, as well as when
  `sig.level = NA`

- parallel:

  for parallel computing for slower simulation experiments, defined
  using the `mirai` package by default (see
  [`runSimulation`](http://philchalmers.github.io/SimDesign/reference/runSimulation.md)
  for details).

  Setting up the cluster and communicating with it takes a few seconds.
  Hence, parallel computing is only faster when the serial version takes
  noticeably longer than this (e.g., slower experiments, or many more
  replications than the default), and can be slower for fast experiments
  such as
  [`p_t.test`](https://philchalmers.github.io/Spower/reference/p_t.test.md)

- cl:

  see
  [`runSimulation`](http://philchalmers.github.io/SimDesign/reference/runSimulation.md)

- packages:

  see
  [`runSimulation`](http://philchalmers.github.io/SimDesign/reference/runSimulation.md)

- ncores:

  see
  [`runSimulation`](http://philchalmers.github.io/SimDesign/reference/runSimulation.md)

- predCI:

  predicting confidence interval level (see
  [`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)).
  When power is estimated this is the level of the Wilson confidence
  interval for the power rate

- predCI.tol:

  predicting confidence interval consistency tolerance for stochastic
  root solver convergence (see
  [`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)).
  Default converges when the power rate CI is consistently within
  `.01/2` of the target power

- verbose:

  logical; should information be printed to the console? By default this
  is determined based on whether the session is interactive or not

- check.interval:

  logical; check the interval range validity (see
  [`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)).
  Disabled by default

- maxiter:

  maximum number of stochastic root-solving iterations. Default is 150,
  though set to 50 for
  [`SpowerCurve`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md)

- wait.time:

  (optional) argument to indicate the time to wait (specified in minutes
  if supplied as a numeric vector). See
  [`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)
  for details and See
  [`timeFormater`](http://philchalmers.github.io/SimDesign/reference/timeFormater.md)
  for further specifications

- lastSpower:

  a previously returned `Spower` object to be updated. Use this if you
  want to continue where an estimate left off but wish to increase the
  precision (e.g., by adding more replications, or by letting the
  stochastic root solver continue searching).

  Note that if the object was not stored use
  [`getLastSpower`](https://philchalmers.github.io/Spower/reference/getLastSpower.md)
  to obtain the last estimated power object

- select:

  a character vector indicating which elements to extract from the
  provided simulation experiment function. By default, all elements from
  the provided function will be used for prospective/post-hoc power,
  while all other analyses use only the first element (or the first
  element in `select`). If the provided function contains information
  not relevant to the power computations (e.g., parameter estimates,
  standard errors, etc) then these should be ignored. To extract the
  complete results post-analysis use
  [`SimResults`](http://philchalmers.github.io/SimDesign/reference/SimResults.md)
  to allow manual summarizing of the stored results (applicable only
  with prospective/post-hoc power)

- control:

  a list of control parameters to pass to
  [`runSimulation`](http://philchalmers.github.io/SimDesign/reference/runSimulation.md)
  or
  [`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)

- x:

  object of class `'Spower'`

- lower:

  lower bound for stochastic search interval. If input contains a
  decimal then `Spower(..., integer)` will be set to `FALSE`

- upper:

  upper bound for stochastic search interval. If input contains a
  decimal then `Spower(..., integer)` will be set to `FALSE`

## Value

an invisible `tibble`/`data.frame`-type object of class `'Spower'`
containing the power results from the simulation experiment

## Details

Five types of power analysis flavors can be performed with `Spower`,
which are triggered based on which supplied input is set to missing
(`NA`):

- A Priori:

  Solve for a missing sample size component (e.g., `n`) to achieve a
  specific target power rate

- Prospective and Post-hoc:

  Estimate the power rate given a set of fixed conditions. If estimates
  of effect sizes and other empirical characteristics (e.g., observed
  sample size) are supplied this results in observed/retrospective power
  (not recommended), while if only sample size is included as the
  observed quantity, but the effect sizes are treated as unknown, then
  this results in post-hoc power (Cohen, 1988)

- Sensitivity:

  Solve a missing effect size value as a function of the other supplied
  constant components

- Criterion:

  Solve the error rate (argument `sig.level`) as a function of the other
  supplied constant components

- Compromise:

  Solve a Type I/Type II error trade-off ratio as a function of the
  other supplied constant components and the target ratio \\q =
  \beta/\alpha\\ (argument `beta_alpha`)

To understand how the package is structured, the first expression in the
`...` argument, which contains the simulation experiment definition for
a single sample, is passed to either
[`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)
or
[`runSimulation`](http://philchalmers.github.io/SimDesign/reference/runSimulation.md)
depending on which element (including the `power` and `sig.level`
arguments) is set to `NA`. For instance, `Spower(p_t.test(n=50, d=.5))`
will perform a prospective/post-hoc power evaluation since `power = NA`
by default, while `Spower(p_t.test(n=NA, d=.5), power = .80)` or,
equivalently, `Spower(p_t.test(n=interval(.,.), d=.5), power = .80)`,
will perform an a priori power analysis to solve the missing `n`
argument.

For expected power computations, the arguments to the simulation
experiment arguments can be specified as a function to reflect the prior
uncertainty. For instance, if
`d_prior <- function() rnorm(1, mean=.5, sd=1/8)` then
`Spower(p_t.test(n=50, d=d_prior())` will compute the expected power
over the prior sampling distribution for `d`

## See also

[`update`](https://rdrr.io/r/stats/update.html),
[`SpowerCurve`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md),
[`SpowerBatch`](https://philchalmers.github.io/Spower/reference/SpowerBatch.md),
[`getLastSpower`](https://philchalmers.github.io/Spower/reference/getLastSpower.md),
[`is.CI_within`](https://philchalmers.github.io/Spower/reference/is.CI_within.md),
[`is.outside_CI`](https://philchalmers.github.io/Spower/reference/is.outside_CI.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

############################
# Independent samples t-test
############################

# Internally defined p_t.test function
args(p_t.test)    # missing arguments required
#> function (n, d, mu = 0, r = NULL, type = "two.sample", n2_n1 = 1, 
#>     alternative = "two.sided", var.equal = TRUE, means = NULL, 
#>     sds = NULL, conf.level = 0.95, dz = NULL, r_pre_post = 0, 
#>     gen_fun = gen_t.test, return_analysis = FALSE, ...) 
#> NULL
# help(p_t.test)  # additional information

# p_* functions generate data and return single p-value
p_t.test(n=50, d=.5)
#> [1] 0.4217979
p_t.test(n=50, d=.5)
#> [1] 0.1190273

# test that it works
Spower(p_t.test(n = 50, d = .5), replications=10)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1    50   0.5      0.05 NA   
#> 
#> Estimate of power: 0.600
#> 95% Confidence Interval: [0.313, 0.832]
#> Execution time (H:M:S): 00:00:00

# also behaves naturally with a pipe
p_t.test(n = 50, d = .5) |> Spower(replications=10)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1    50   0.5      0.05 NA   
#> 
#> Estimate of power: 0.500
#> 95% Confidence Interval: [0.237, 0.763]
#> Execution time (H:M:S): 00:00:00

# \donttest{

# Estimate power given fixed inputs (prospective power analysis)
out <- Spower(p_t.test(n = 50, d = .5))
summary(out)   # extra information
#> $sessionInfo
#> ─ Session info ───────────────────────────────────────────────────────────────
#>  setting  value
#>  version  R version 4.6.2 (2026-10-29)
#>  os       Ubuntu 26.04.1 LTS
#>  system   x86_64, linux-gnu
#>  ui       X11
#>  language en
#>  collate  C
#>  ctype    C.UTF-8
#>  tz       UTC
#>  date     2026-12-28
#>  pandoc   3.8.3 @ /opt/hostedtoolcache/pandoc/3.8.3/x64/ (via rmarkdown)
#>  quarto   NA
#> 
#> ─ Packages ───────────────────────────────────────────────────────────────────
#>  package      * version  date (UTC) lib source
#>  abind          1.4-8    2024-09-12 [1] RSPM
#>  askpass        1.2.1    2024-10-04 [1] RSPM
#>  audio          0.1-13   2026-12-09 [1] RSPM
#>  beepr          2.0.1    2026-11-06 [1] RSPM
#>  brio           1.1.5    2024-04-24 [1] RSPM
#>  bslib          0.12.0   2026-08-04 [1] RSPM
#>  cachem         1.1.0    2024-05-16 [1] RSPM
#>  car            3.1-5    2026-02-03 [1] RSPM
#>  carData        3.0-6    2026-01-30 [1] RSPM
#>  charport       0.3.0    2026-11-27 [1] RSPM
#>  class          7.3-24   2026-08-03 [3] CRAN (R 4.6.2)
#>  cli            3.6.6    2026-04-09 [1] RSPM
#>  clipr          0.8.1    2026-05-25 [1] RSPM
#>  cocor          1.1-4    2022-06-28 [1] RSPM
#>  codetools      0.2-20   2024-03-31 [3] CRAN (R 4.6.2)
#>  curl           8.3.0    2026-12-11 [1] RSPM
#>  data.table     1.18.6.1 2026-08-24 [1] RSPM
#>  desc           1.4.3    2023-12-10 [1] RSPM
#>  digest         0.6.39   2025-11-19 [1] RSPM
#>  downlit        0.4.5    2025-11-14 [1] RSPM
#>  dplyr          1.2.1    2026-04-03 [1] RSPM
#>  e1071          1.7-17   2025-12-18 [1] RSPM
#>  EnvStats       4.0.1    2026-12-11 [1] RSPM
#>  evaluate       1.0.5    2025-08-27 [1] RSPM
#>  fansi          1.0.7    2025-11-19 [1] RSPM
#>  farver         2.1.2    2024-05-13 [1] RSPM
#>  fastmap        1.2.0    2024-05-15 [1] RSPM
#>  fontawesome    0.5.3    2024-11-16 [1] RSPM
#>  Formula        1.2-6    2026-08-03 [1] RSPM
#>  fs             2.1.0    2026-04-18 [1] RSPM
#>  future         1.83.0   2026-12-05 [1] RSPM
#>  future.apply   1.21.0   2026-10-16 [1] RSPM
#>  generics       0.1.4    2025-05-09 [1] RSPM
#>  ggplot2        4.0.5    2026-12-03 [1] RSPM
#>  globals        0.21.0   2026-12-17 [1] RSPM
#>  glue           1.8.1    2026-04-17 [1] RSPM
#>  gtable         0.3.6    2024-10-25 [1] RSPM
#>  htmltools      0.5.9    2025-12-04 [1] RSPM
#>  htmlwidgets    1.6.4    2023-12-06 [1] RSPM
#>  httr           1.4.9    2026-09-01 [1] RSPM
#>  httr2          1.3.0    2026-07-13 [1] RSPM
#>  jquerylib      0.1.4    2021-04-26 [1] RSPM
#>  jsonlite       2.1.0    2026-12-22 [1] RSPM
#>  knitr          1.53     2026-12-23 [1] RSPM
#>  lavaan         0.7-4    2026-12-05 [1] RSPM
#>  lifecycle      1.0.5    2026-01-08 [1] RSPM
#>  listenv        1.2.0    2026-12-17 [1] RSPM
#>  magrittr       2.0.5    2026-04-04 [1] RSPM
#>  memoise        2.0.1    2021-11-26 [1] RSPM
#>  mirai          2.7.4    2026-11-02 [1] RSPM
#>  mnormt         2.1.2    2026-01-27 [1] RSPM
#>  nanonext       1.10.4   2026-10-30 [1] RSPM
#>  openssl        3.0.0    2026-12-07 [1] RSPM
#>  otel           0.3.0    2026-11-07 [1] RSPM
#>  parallelly     1.50.0   2026-10-31 [1] RSPM
#>  pbapply        1.7-5    2026-09-01 [1] RSPM
#>  pbivnorm       0.6.0    2015-01-23 [1] RSPM
#>  pillar         1.11.1   2025-09-17 [1] RSPM
#>  pkgconfig      2.0.3    2019-09-22 [1] RSPM
#>  pkgdown        2.2.1    2026-07-07 [1] any (@2.2.1)
#>  plotly         4.12.1   2026-07-22 [1] RSPM
#>  progressr      1.2.0    2026-12-21 [1] RSPM
#>  proxy          0.4-29   2025-12-29 [1] RSPM
#>  purrr          1.3.0    2026-12-15 [1] RSPM
#>  qs2            0.5.0    2026-11-28 [1] RSPM
#>  quadprog       1.5-8    2019-11-20 [1] RSPM
#>  R.methodsS3    1.8.2    2022-06-13 [1] RSPM
#>  R.oo           1.27.1   2025-05-02 [1] RSPM
#>  R.utils        2.13.0   2025-02-24 [1] RSPM
#>  R6             2.6.1    2025-02-15 [1] RSPM
#>  ragg           1.6.0    2026-12-09 [1] RSPM
#>  RColorBrewer   1.1-3    2022-04-03 [1] RSPM
#>  Rcpp           1.1.2    2026-07-05 [1] RSPM
#>  RcppParallel   6.2.2    2026-12-15 [1] RSPM
#>  rlang          1.3.0    2026-07-05 [1] RSPM
#>  rmarkdown      2.33     2026-12-22 [1] RSPM
#>  S7             1.0.1    2026-12-04 [1] RSPM
#>  sass           0.5.0    2026-11-20 [1] RSPM
#>  scales         1.4.0    2025-04-24 [1] RSPM
#>  sessioninfo    1.2.4    2026-06-04 [1] RSPM
#>  SimDesign    * 2.29     2026-12-10 [1] RSPM
#>  Spower       * 0.8.1    2026-12-28 [1] local
#>  systemfonts    1.3.6    2026-12-10 [1] RSPM
#>  testthat       3.3.2    2026-01-11 [1] RSPM
#>  textshaping    1.1.0    2026-11-20 [1] RSPM
#>  tibble         3.3.1    2026-01-11 [1] RSPM
#>  tidyr          1.3.2    2025-12-19 [1] RSPM
#>  tidyselect     1.2.1    2024-03-11 [1] RSPM
#>  vctrs          0.7.4    2026-12-10 [1] RSPM
#>  viridisLite    0.4.3    2026-02-04 [1] RSPM
#>  whisker        0.4.1    2022-12-05 [1] RSPM
#>  withr          3.0.3    2026-06-19 [1] RSPM
#>  xfun           0.64     2026-12-17 [1] RSPM
#>  xml2           1.6.0    2026-06-22 [1] RSPM
#>  yaml           2.3.12   2025-12-10 [1] RSPM
#> 
#>  [1] /home/runner/work/_temp/Library
#>  [2] /opt/R/4.6.2/lib/R/site-library
#>  [3] /opt/R/4.6.2/lib/R/library
#>  * ── Packages attached to the search path.
#> 
#> ──────────────────────────────────────────────────────────────────────────────
#> 
#> $packages
#>   packages versions
#> 1   Spower    0.8.1
#> 
#> $seeds
#> [1] 1910432787
#> 
#> $ncores
#> [1] 1
#> 
#> $date_completed
#> [1] Mon Dec 28 13:56:04 2026
#> 
#> $total_elapsed_time
#> [1] 2.09s
#> 
#> $fixed_objects
#> $fixed_objects$sig.level
#> [1] 0.05
#> 
#> $fixed_objects$sig.direction
#> [1] "below"
#> 
#> $fixed_objects$expr
#> p_t.test(n = 50, d = 0.5)
#> 
#> $fixed_objects$pick
#> character(0)
#> 
#> $fixed_objects$parent_frame
#> <environment: 0x5652abad3588>
#> 
#> 
#> $SEED_history
#> [1] 1910432787
#> 
#> $power.CI
#>          CI_2.5   CI_97.5
#> power 0.6967911 0.7146508
#> 
as.data.frame(out)  # coerced to data.frame
#>        n   d sig.level  power    CI_2.5   CI_97.5
#> power 50 0.5      0.05 0.7058 0.6967911 0.7146508

# increase precision (not run)
# p_t.test(n = 50, d = .5) |> Spower(replications=30000)

# alternatively, increase precision from previous object.
#   Here we add 20000 more replications on top of the previous 10000
p_t.test(n = 50, d = .5) |>
  Spower(replications=20000, lastSpower=out) -> out2
out2$REPLICATIONS  # total of 30000 replications for estimate
#> [1] 30000

# previous analysis not stored to object, but can be retrieved
out <- getLastSpower()
out   # as though it were stored from Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1    50   0.5      0.05 NA   
#> 
#> Estimate of power: 0.702
#> 95% Confidence Interval: [0.697, 0.707]
#> Execution time (H:M:S): 00:00:03

# Same as above, but executed with multiple cores (not run)
if (FALSE) { # \dontrun{
p_t.test(n = 50, d = .5) |>
   Spower(replications=30000, parallel=TRUE, ncores=2)
} # }

# Solve N to get .80 power (a priori power analysis)
p_t.test(n = interval(2,500), d = .5) |> Spower(power=.8) -> out
summary(out)  # extra information
#> $root
#> [1] 64.22895
#> 
#> $predCI.root
#>   CI_2.5  CI_97.5 
#> 63.35048 65.27117 
#> 
#> $b
#> [1] 0.8
#> 
#> $predCI.b
#> [1] 0.7950837 0.8048273
#> 
#> $terminated_early
#> [1] TRUE
#> 
#> $time
#> [1] 10.81s
#> 
#> $iterations
#> [1] 95
#> 
#> $total.replications
#> [1] 30400
#> 
#> $tab
#>            y  x  reps
#> 3  0.7225806 59   310
#> 5  0.7800000 61   450
#> 6  0.7986111 62  1440
#> 7  0.7937790 63 10770
#> 8  0.7992806 64  5560
#> 9  0.8002081 65  9610
#> 10 0.8064516 66   930
#> 12 0.8250000 68   360
#> 
plot(out)

plot(out, type = 'history')


# total sample size required
ceiling(out$n) * 2
#> [1] 130

# equivalently, using NA within the experiment definition
p_t.test(n = NA, d = .5) |> Spower(power=.8, interval=c(2,500))
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <dbl>
#> 1    NA   0.5      0.05   0.8
#> 
#> Estimate of n: 64.2
#> 95% Confidence Interval: [63.3, 65.0]
#> Execution time (H:M:S): 00:00:10

# same as above, but in parallel with 2 cores
out.par <- p_t.test(n = interval(2,500), d = .5) |>
  Spower(power=.8, parallel=TRUE, ncores=2)
summary(out.par)
#> $root
#> [1] 63.53818
#> 
#> $predCI.root
#>   CI_2.5  CI_97.5 
#> 62.45703 64.65364 
#> 
#> $b
#> [1] 0.8
#> 
#> $predCI.b
#> [1] 0.7950698 0.8048407
#> 
#> $terminated_early
#> [1] TRUE
#> 
#> $time
#> [1] 14.02s
#> 
#> $iterations
#> [1] 94
#> 
#> $total.replications
#> [1] 29900
#> 
#> $tab
#>            y  x  reps
#> 8  0.7875000 60   640
#> 9  0.7852679 61  4480
#> 10 0.7922535 62  4260
#> 11 0.7971259 63 10090
#> 12 0.8035971 64  4170
#> 13 0.8011029 65  2720
#> 14 0.8245614 66  1710
#> 18 0.8181818 72   330
#> 

# similar information from pwr package
(pwr <- pwr::pwr.t.test(d=.5, power=.80))
#> 
#>      Two-sample t test power calculation 
#> 
#>               n = 63.76561
#>               d = 0.5
#>       sig.level = 0.05
#>           power = 0.8
#>     alternative = two.sided
#> 
#> NOTE: n is number in *each* group
#> 
ceiling(pwr$n) * 2
#> [1] 128

# If greater precision is required and the user has a specific amount of
# time they are willing to wait (e.g., 5 minutes) then wait.time can be used.
# Below estimates root after searching for 1 minute, and run in parallel
# with 2 cores (not run)
if (FALSE) { # \dontrun{
p_t.test(n = interval(2,500), d = .5) |>
  Spower(power=.8, wait.time='1', parallel=TRUE, ncores=2)
} # }

# Similar to above for precision improvements, however letting
#  the root solver continue searching from an early search history.
#  Usually a good idea to increase the maxiter and lower the predCI.tol
p_t.test(n = interval(2,500), d = .5) |>
  Spower(power=.8, lastSpower=out,
        maxiter=200, predCI.tol=.008) #starts at last iteration in "out"
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <dbl>
#> 1    NA   0.5      0.05   0.8
#> 
#> Estimate of n: 64.2
#> 95% Confidence Interval: [63.5, 65.0]
#> Execution time (H:M:S): 00:00:07

# Solve d to get .80 power (sensitivity power analysis)
p_t.test(n = 50, d = interval(.1, 2)) |> Spower(power=.8)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <dbl>
#> 1    50    NA      0.05   0.8
#> 
#> Estimate of d: 0.565
#> 95% Confidence Interval: [0.562, 0.568]
#> Execution time (H:M:S): 00:00:09
pwr::pwr.t.test(n=50, power=.80) # compare
#> 
#>      Two-sample t test power calculation 
#> 
#>               n = 50
#>               d = 0.565858
#>       sig.level = 0.05
#>           power = 0.8
#>     alternative = two.sided
#> 
#> NOTE: n is number in *each* group
#> 

# Solve alpha that would give power of .80 (criterion power analysis)
#    interval not required (set to interval = c(0, 1))
p_t.test(n = 50, d = .5) |> Spower(power=.80, sig.level=NA)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <dbl>
#> 1    50   0.5        NA   0.8
#> 
#> Estimate of sig.level: 0.102
#> 95% Confidence Interval: [0.099, 0.104]
#> Execution time (H:M:S): 00:00:09

# Solve beta/alpha ratio to specific error trade-off constant
#   (compromise power analysis)
out <- p_t.test(n = 50, d = .5) |> Spower(beta_alpha = 2)
with(out, (1-power)/sig.level)   # solved ratio
#> [1] 2

# update beta_alpha criteria without re-simulating
(out2 <- update(out, beta_alpha=4))
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 5
#>       n     d sig.level power beta_alpha
#>   <dbl> <dbl>     <dbl> <lgl>      <dbl>
#> 1    50   0.5        NA NA             4
#> 
#> Estimate of Type I error rate (alpha/sig.level): 0.065
#> 95% Confidence Interval: [0.061, 0.070]
#> 
#> Estimate of power (1-beta): 0.738
#> 95% Confidence Interval: [0.730, 0.747]
#> Execution time (H:M:S): 00:00:01
with(out2, (1-power)/sig.level)   # solved ratio
#> [1] 4

##############
# Power Curves
##############

# SpowerCurve() has similar input, though requires varying argument
p_t.test(d=.5) |> SpowerCurve(n=c(30, 60, 90))
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula

# solve n given power and plot
p_t.test(n=NA, d=.5) |> SpowerCurve(power=c(.2, .5, .8), interval=c(2,500))
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula

# multiple varying components
p_t.test() |> SpowerCurve(n=c(30,60,90), d=c(.2, .5, .8))
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula

################
# Expected Power
################

# Expected power computed by including effect size uncertainty.
# For instance, belief is that the true d is somewhere around d ~ N(.5, 1/8)
dprior <- function(x, mean=.5, sd=1/8) dnorm(x, mean=mean, sd=sd)
curve(dprior, -1, 2, main=expression(d %~% N(0.5, 1/8)),
      xlab='d', ylab='density')


# For Spower, define prior sampler for specific parameter(s)
d_prior <- function() rnorm(1, mean=.5, sd=1/8)
d_prior(); d_prior(); d_prior()
#> [1] 0.5034748
#> [1] 0.578103
#> [1] 0.4424055

# Replace d constant with d_prior to compute expected power
p_t.test(n = 50, d = d_prior()) |> Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n       d sig.level power
#>   <dbl>   <dbl>     <dbl> <lgl>
#> 1    50 0.71941      0.05 NA   
#> 
#> Estimate of power: 0.663
#> 95% Confidence Interval: [0.654, 0.672]
#> Execution time (H:M:S): 00:00:01

# A priori power analysis using expected power
p_t.test(n = interval(2,500), d = d_prior()) |> Spower(power=.8)
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n       d sig.level power
#>   <dbl>   <dbl>     <dbl> <dbl>
#> 1    NA 0.28775      0.05   0.8
#> 
#> Estimate of n: 74.2
#> 95% Confidence Interval: [72.9, 75.6]
#> Execution time (H:M:S): 00:00:14
pwr::pwr.t.test(d=.5, power=.80) # expected power result higher than fixed d
#> 
#>      Two-sample t test power calculation 
#> 
#>               n = 63.76561
#>               d = 0.5
#>       sig.level = 0.05
#>           power = 0.8
#>     alternative = two.sided
#> 
#> NOTE: n is number in *each* group
#> 


###############
# Customization
###############

#   Make edits to the function for customization
if(interactive()){
    p_my_t.test <- edit(p_t.test)
    args(p_my_t.test)
    body(p_my_t.test)
}

# Alternatively, define a custom function (potentially based on the template)
p_my_t.test <- function(n, d, var.equal=FALSE, n2_n1=1, df=10){

    # Welch power analysis with asymmetric distributions
    # group2 as large as group1 by default

    # degree of skewness controlled via chi-squared distribution's df
    group1 <- rchisq(n, df=df)
    group1 <-  (group1 - df) / sqrt(2*df)   # Adjusted mean to 0, sd = 1
    group2 <- rnorm(n*n2_n1, mean=d)
    dat <- data.frame(group = factor(rep(c('G1', 'G2'),
                                     times = c(n, n*n2_n1))),
              DV = c(group1, group2))
    obj <- t.test(DV ~ group, dat, var.equal=var.equal)
    p <- obj$p.value
    p
}

# Solve N to get .80 power (a priori power analysis), using defaults
p_my_t.test(n = interval(2,500), d = .5, n2_n1=2) |>
  Spower(power=.8) -> out

# total sample size required
with(out, ceiling(n) + ceiling(n * 2))
#> [1] 150

# Solve N to get .80 power (a priori power analysis), assuming
#   equal variances, group2 2x as large as group1, large skewness
p_my_t.test(n = interval(30,100), d=.5, var.equal=TRUE, n2_n1=2, df=3) |>
  Spower(power=.8) -> out2

# total sample size required
with(out2, ceiling(n) + ceiling(n * 2))
#> [1] 149

# prospective power, can be used to extract the adjacent information
p_my_t.test(n = 100, d = .5) |> Spower() -> post

###############################
# Using CIs instead of p-values
###############################

# CI test returning TRUE if psi0 is outside the 95% CI
ci_ind.t.test <- function(n, d, psi0=0, conf.level=.95){
  g1 <- rnorm(n)
  g2 <- rnorm(n, mean=d)
  CI <- t.test(g2, g1, var.equal=TRUE,conf.level=conf.level)$conf.int
  is.outside_CI(psi0, CI)
}

# returns logical
ci_ind.t.test(n=100, d=.2)
#> [1] FALSE
ci_ind.t.test(n=100, d=.2)
#> [1] FALSE

# simulated prospective power
ci_ind.t.test(n=100, d=.2) |> Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1   100   0.2      0.05 NA   
#> 
#> Estimate of power: 0.291
#> 95% Confidence Interval: [0.282, 0.300]
#> Execution time (H:M:S): 00:00:01

# compare to pwr package
pwr::pwr.t.test(n=100, d=.2)
#> 
#>      Two-sample t test power calculation 
#> 
#>               n = 100
#>               d = 0.2
#>       sig.level = 0.05
#>           power = 0.2906459
#>     alternative = two.sided
#> 
#> NOTE: n is number in *each* group
#> 

############################
# Equivalence test power using CIs
#
# H0: population d is outside interval [LB, UB] (not tolerably equivalent)
# H1: population d is within interval [LB, UB]  (tolerably equivalent)

# CI test returning TRUE if CI is within tolerable equivalence range (tol)
ci_equiv.t.test <- function(n, d, tol, conf.level=.95){
  g1 <- rnorm(n)
  g2 <- rnorm(n, mean=d)
  CI <- t.test(g2, g1, var.equal=TRUE,conf.level=conf.level)$conf.int
  is.CI_within(CI, tol)
}

# evaluate if CI is within tolerable interval (tol)
ci_equiv.t.test(n=1000, d=.2, tol=c(.1, .3))
#> [1] FALSE

# simulated prospective power
ci_equiv.t.test(n=1000, d=.2, tol=c(.1, .3)) |> Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1  1000   0.2      0.05 NA   
#> 
#> Estimate of power: 0.216
#> 95% Confidence Interval: [0.208, 0.224]
#> Execution time (H:M:S): 00:00:02

# higher power with larger N (more precision) or wider tol interval
ci_equiv.t.test(n=2000, d=.2, tol=c(.1, .3)) |> Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1  2000   0.2      0.05 NA   
#> 
#> Estimate of power: 0.782
#> 95% Confidence Interval: [0.774, 0.790]
#> Execution time (H:M:S): 00:00:02
ci_equiv.t.test(n=1000, d=.2, tol=c(.1, .5)) |> Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1  1000   0.2      0.05 NA   
#> 
#> Estimate of power: 0.612
#> 95% Confidence Interval: [0.602, 0.621]
#> Execution time (H:M:S): 00:00:02

####
# superiority test (one-tailed)
# H0: population d is less than LB    (not superior)
# H1: population d is greater than LB (superior)

# set upper bound to Inf as it's not relevant, and reduce conf.level
#   to reflect one-tailed test
ci_equiv.t.test(n=1000, d=.2, tol=c(.1, Inf), conf.level=.90) |>
  Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 5
#>       n     d conf.level sig.level power
#>   <dbl> <dbl>      <dbl>     <dbl> <lgl>
#> 1  1000   0.2        0.9      0.05 NA   
#> 
#> Estimate of power: 0.724
#> 95% Confidence Interval: [0.715, 0.732]
#> Execution time (H:M:S): 00:00:02

# higher LB means greater requirement for defining superiority (less power)
ci_equiv.t.test(n=1000, d=.2, tol=c(.15, Inf), conf.level=.90) |>
  Spower()
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 5
#>       n     d conf.level sig.level power
#>   <dbl> <dbl>      <dbl>     <dbl> <lgl>
#> 1  1000   0.2        0.9      0.05 NA   
#> 
#> Estimate of power: 0.301
#> 95% Confidence Interval: [0.292, 0.310]
#> Execution time (H:M:S): 00:00:02

# }
```
