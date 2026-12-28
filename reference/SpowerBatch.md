# Spower evaluations across different combinations

The function `SpowerBatch` can be used to run
[`Spower`](https://philchalmers.github.io/Spower/reference/Spower.md)
across different simulation combinations, returning a `list` of results
instead. Can also be used as a pre-computing step before using
[`SpowerCurve`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md),
and shares the same syntax specification (see
[`SpowerCurve`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md)
for further examples).

## Usage

``` r
SpowerBatch(
  ...,
  interval = NULL,
  power = NA,
  sig.level = 0.05,
  beta_alpha = NULL,
  sig.direction = "below",
  replications = 10000,
  integer,
  fully.crossed = TRUE,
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
  select = NULL,
  control = list()
)

# S3 method for class 'SpowerBatch'
print(x, ...)

# S3 method for class 'SpowerBatch'
as.data.frame(x, ...)
```

## Arguments

- ...:

  first expression input must be identical to `...` in
  [`Spower`](https://philchalmers.github.io/Spower/reference/Spower.md),
  while the remaining named inputs must match the arguments to this
  expression to indicate which variables should be modified across the
  batch. Providing `NA` values is also supported to solve the missing
  component.

- interval:

  required search interval to use when
  [`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)
  is called to perform stochastic root solving. Note that for compromise
  analyses, where the `sig.level` is set to `NA`, if not set explicitly
  then the interval will default to `c(0,1)`.

  Alternatively, though only for the function
  [`Spower()`](https://philchalmers.github.io/Spower/reference/Spower.md),
  the function
  [`interval`](https://philchalmers.github.io/Spower/reference/Spower.md)
  can be used within the experiment function definition where the
  canonical `NA` placeholder is used. Arguments from
  [`interval`](https://philchalmers.github.io/Spower/reference/Spower.md)
  will then be extracted and passed to
  [`Spower`](https://philchalmers.github.io/Spower/reference/Spower.md)
  as usual. Note that this is not supported in `SpowerBatch` and
  `SpowerCurve` as multiple interval definitions are often required;
  hence, `NA` placeholders are always required in these wrapper
  functions

- power:

  power level to use. If set to `NA` (default) then the empirical power
  will be estimated given the fixed `...` inputs (e.g., for
  prospective/post-hoc power analysis). For
  [`SpowerCurve`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md)
  and `SpowerBatch` this can be a vector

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

- fully.crossed:

  logical; should the supplied conditions to `SpowerBatch` be fully
  crossed? Passed to the same argument documented in
  [`createDesign`](http://philchalmers.github.io/SimDesign/reference/createDesign.md)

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

  object of class `'SpowerBatch'`

## Value

a `list` of class `'SpowerBatch'` containing one
[`Spower`](https://philchalmers.github.io/Spower/reference/Spower.md)
object for each condition

## See also

[`Spower`](https://philchalmers.github.io/Spower/reference/Spower.md),
[`SpowerCurve`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md),
[`getLastSpower`](https://philchalmers.github.io/Spower/reference/getLastSpower.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

##############################################
# SpowerBatch() examples
##############################################

if (FALSE) { # \dontrun{

# estimate power given varying sample sizes
p_t.test(d=0.2) |>
  SpowerBatch(n=c(30, 90, 270, 550), replications=1000) -> nbatch
nbatch

# can be stacked to view the output as data.frame
as.data.frame(nbatch)

# plot with SpowerCurve()
SpowerCurve(batch=nbatch)

# equivalent, but re-runs the computations
p_t.test(d=0.2) |> SpowerCurve(n=c(30, 90, 270, 550), replications=1000)

# estimate power given varying sample sizes and effect size
p_t.test() |> SpowerBatch(n=c(30, 90, 270, 550),
                          d=c(.2, .5, .8), replications=1000) -> ndbatch
ndbatch

# plot with SpowerCurve()
SpowerCurve(batch=ndbatch)

# For non-crossed experimental combinations, pass fully.crossed = FALSE. Note
# that this requires the lengths of the inputs to match
p_t.test() |> SpowerBatch(n=c(30, 90, 270),
           d=c(.2, .5, .8), replications=1000, fully.crossed=FALSE) -> batch3


##############################

# Batches also useful for drawing graphics outside of current framework
# in SpowerCurve(). Below an image is drawn pertaining to the distribution
# of the effects (H0 vs Ha hypotheses), giving the classic sampling
# distribution comparisons of the effect sizes, however presents the
# information using kernel density plots as this may be useful when the
# sampling distributions are non-normal

# Define wrapper function that returns p-value and estimated mean difference
Ice_T <- function(...){
    out <- p_t.test(..., return_analysis=TRUE)
    ret <- c(p=out$p.value, mu_d=unname(with(out, estimate[1] - estimate[2])))
   ret
}

# wrapper returns p-value and effect size of interest
Ice_T(n=90, d=.5)

# run batch mode to get 4 mean difference combinations, selecting out only
# the 'p' for the power-analysis portions
batch <- Ice_T(n=90) |>
   SpowerBatch(d=c(0, .2, .5, .8), select="p")
batch
as.data.frame(batch)

# create big table of results across the batches
results <- SimResults(batch, rbind=TRUE)
results$d <- factor(results$d)
results

# draw H0 vs Ha relationships for each effect size
library(ggplot2)
library(patchwork)
gg1 <- ggplot(subset(results, d %in% c(0, .2)),
        aes(mu_d, colour=d)) +
  geom_density() + ggtitle('Small effect (d = 0.2)') +
  theme(legend.position='none') +
  xlab(expression(mu[d])) + xlim(c(-0.75, 1.5))
gg2 <- ggplot(subset(results, d %in% c(0, .5)),
        aes(mu_d, colour=d)) +
    geom_density() + ggtitle('Medium effect (d = 0.5)') +
    theme(legend.position='none') + xlab(expression(mu[d])) +
    xlim(c(-0.75, 1.5))
gg3 <- ggplot(subset(results, d %in% c(0, .8)),
        aes(mu_d, colour=d)) +
    geom_density() + ggtitle('Large effect (d = 0.8)') +
    theme(legend.position='none') + xlab(expression(mu[d])) +
    xlim(c(-0.75, 1.5))

gg1 / gg2 / gg3

} # }

```
