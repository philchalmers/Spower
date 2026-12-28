# Draw power curve from simulation functions

`SpowerCurve` draws power curves that either a) estimate the power given
a set of varying conditions or b) solves a set of root conditions given
fixed values of power. Confidence/predicted confidence intervals are
included in the output to reflect the estimate uncertainties, though
note that fewer replications/iterations are used compared to
[`Spower`](https://philchalmers.github.io/Spower/reference/Spower.md) as
the goal is visualization of competing variable inputs rather than
precision of a given input.

## Usage

``` r
SpowerCurve(
  ...,
  interval = NULL,
  power = NA,
  sig.level = 0.05,
  sig.direction = "below",
  replications = 2500,
  integer,
  plotCI = TRUE,
  plotly = TRUE,
  target.power = NULL,
  parallel = FALSE,
  cl = NULL,
  packages = NULL,
  ncores = parallelly::availableCores(omit = 1L),
  predCI = 0.95,
  predCI.tol = 0.01,
  verbose = interactive(),
  check.interval = FALSE,
  maxiter = 50,
  wait.time = NULL,
  select = NULL,
  batch = NULL,
  control = list()
)
```

## Arguments

- ...:

  first expression input must be identical to `...` in
  [`Spower`](https://philchalmers.github.io/Spower/reference/Spower.md),
  while the remaining named inputs must match the arguments to this
  expression to indicate which variables should be modified in the
  resulting power curves. Providing `NA` values is also supported to
  solve the missing component.

  Note that only the first three named arguments will be plotted using
  the x-y, colour, and facet wrap aesthetics, respectively. However, if
  necessary the data can be extracted for further visualizations via
  [`ggplot_build`](https://ggplot2.tidyverse.org/reference/ggplot_build.html)
  to provide more customized control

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
  prospective/post-hoc power analysis). For `SpowerCurve` and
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

- sig.direction:

  a character vector that is either `'below'` (default) or `'above'` to
  indicate which direction relative to `sig.level` is considered
  significant. This is useful, for instance, when forming cutoffs for
  Bayesian posterior probabilities organized to show support for the
  hypothesis of interest (\\P(H_1\|D)\\). As an example, setting
  `sig.level = .95` with `sig.direction = 'above'` flags a sample as
  'significant' whenever the posterior probability is greater than .95.

- replications:

  number of replications to use for each condition when estimating
  power. Default is 2500

- integer:

  a logical value indicating whether the search iterations use integers
  or doubles.

  If missing, automatically set to `FALSE` if `interval` contains
  non-integer numbers or the range is less than 5, as well as when
  `sig.level = NA`

- plotCI:

  logical; include confidence/predicted confidence intervals in plots?

- plotly:

  logical; draw the graphic into the interactive `plotly` interface? If
  `FALSE` the ggplot2 object will be returned instead

- target.power:

  (optional) numeric vector of power levels (e.g., `.80`) to mark with
  horizontal reference lines. Only applicable when power is on the
  y-axis (i.e., when `power = NA`)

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

  maximum number of stochastic root-solving iterations for each
  condition. Default is 50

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

- batch:

  if
  [`SpowerBatch`](https://philchalmers.github.io/Spower/reference/SpowerBatch.md)
  were previously used to perform the computations then this information
  can be provided to this `batch` argument to avoid recomputing

- control:

  a list of control parameters to pass to
  [`runSimulation`](http://philchalmers.github.io/SimDesign/reference/runSimulation.md)
  or
  [`SimSolve`](http://philchalmers.github.io/SimDesign/reference/SimSolve.md)

## Value

a ggplot2 object automatically rendered with `plotly` for interactivity

## See also

[`Spower`](https://philchalmers.github.io/Spower/reference/Spower.md),
[`SpowerBatch`](https://philchalmers.github.io/Spower/reference/SpowerBatch.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{

##############################################
# SpowerCurve() examples
##############################################

# estimate power given varying sample sizes
gg <- p_t.test(d=0.2) |> SpowerCurve(n=c(30, 90, 270, 550))
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula

# Output ggplot2 object (rendered with plotly); hence, can be modified
library(ggplot2)
gg + geom_text(aes(label=power), size=5, colour='red', nudge_y=.05) +
  ylab(expression(1-beta)) + theme_grey()


# mark the sample sizes that reach 80% power
p_t.test(d=0.2) |> SpowerCurve(n=c(30, 90, 270, 550), target.power=.80)
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula

# Increase precision by using 5000 replications (default is 2500). Parallel
#   computations generally recommended in this case to save time
p_t.test(d=0.2) |> SpowerCurve(n=c(30, 90, 270, 550),
                               replications=5000, parallel=TRUE, ncores=2)
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula

# estimate sample sizes given varying power
p_t.test(n=NA, d=0.2) |>
  SpowerCurve(power=c(.2, .4, .6, .8), interval=c(10, 1000))
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula

# get information from last printed graphic instead of saving
gg <- last_plot()
gg + coord_flip() # flip coordinates to put power on y-axis


# estimate power varying d
p_t.test(n=50) |> SpowerCurve(d=seq(.1, 1, by=.2))
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula

# estimate d varying power
p_t.test(n=50, d=NA) |>
  SpowerCurve(power=c(.2, .4, .6, .8), interval=c(.01, 1))
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula

# estimate n at constant power while varying three inputs:
#   d (x-axis), alternative (colour), and allocation ratio n2_n1 (facets)
p_t.test(n=NA) |>
  SpowerCurve(d=c(.3, .5, .8), alternative=c('two.sided', 'greater'),
              n2_n1=c(1, 2), power=.80, interval=c(10, 500))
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


#####

# vary two inputs instead of one (second input uses colour aesthetic)
p_t.test() |> SpowerCurve(n=c(30, 90, 270, 550),
                         d=c(.2, .5, .8))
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

# extract data for alternative presentations
build <- ggplot_build(last_plot())
build
#> <ggplot2::ggplot_built>
#>  @ data  : List of 3
#>  .. $ :'data.frame': 12 obs. of  12 variables:
#>  ..  ..$ ymin       : num [1:12] 0.111 0.253 0.61 0.905 0.473 ...
#>  ..  ..$ ymax       : num [1:12] 0.137 0.287 0.648 0.927 0.512 ...
#>  ..  ..$ x          : num [1:12] 30 90 270 550 30 90 270 550 30 90 ...
#>  ..  ..$ y          : num [1:12] 0.111 0.253 0.61 0.905 0.473 ...
#>  ..  ..$ colour     : chr [1:12] "#0072B2" "#0072B2" "#0072B2" "#0072B2" ...
#>  ..  ..$ fill       : chr [1:12] "#0072B2" "#0072B2" "#0072B2" "#0072B2" ...
#>  ..  ..$ PANEL      : Factor w/ 1 level "1": 1 1 1 1 1 1 1 1 1 1 ...
#>  ..  ..$ group      : int [1:12] 1 1 1 1 2 2 2 2 3 3 ...
#>  ..  ..$ flipped_aes: logi [1:12] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>  ..  ..$ linewidth  : num [1:12] 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 ...
#>  ..  ..$ linetype   : chr [1:12] "dashed" "dashed" "dashed" "dashed" ...
#>  ..  ..$ alpha      : num [1:12] 0.2 0.2 0.2 0.2 0.2 0.2 0.2 0.2 0.2 0.2 ...
#>  .. $ :'data.frame': 12 obs. of  10 variables:
#>  ..  ..$ x          : num [1:12] 30 90 270 550 30 90 270 550 30 90 ...
#>  ..  ..$ y          : num [1:12] 0.123 0.27 0.629 0.916 0.492 ...
#>  ..  ..$ colour     : chr [1:12] "#0072B2" "#0072B2" "#0072B2" "#0072B2" ...
#>  ..  ..$ fill       : chr [1:12] "#0072B2" "#0072B2" "#0072B2" "#0072B2" ...
#>  ..  ..$ PANEL      : Factor w/ 1 level "1": 1 1 1 1 1 1 1 1 1 1 ...
#>  ..  ..$ group      : int [1:12] 1 1 1 1 2 2 2 2 3 3 ...
#>  ..  ..$ flipped_aes: logi [1:12] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>  ..  ..$ linewidth  : num [1:12] 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 ...
#>  ..  ..$ linetype   : int [1:12] 1 1 1 1 1 1 1 1 1 1 ...
#>  ..  ..$ alpha      : logi [1:12] NA NA NA NA NA NA ...
#>  .. $ :'data.frame': 12 obs. of  10 variables:
#>  ..  ..$ x     : num [1:12] 30 90 270 550 30 90 270 550 30 90 ...
#>  ..  ..$ y     : num [1:12] 0.123 0.27 0.629 0.916 0.492 ...
#>  ..  ..$ colour: chr [1:12] "#0072B2" "#0072B2" "#0072B2" "#0072B2" ...
#>  ..  ..$ fill  : chr [1:12] "#0072B2" "#0072B2" "#0072B2" "#0072B2" ...
#>  ..  ..$ PANEL : Factor w/ 1 level "1": 1 1 1 1 1 1 1 1 1 1 ...
#>  ..  ..$ group : int [1:12] 1 1 1 1 2 2 2 2 3 3 ...
#>  ..  .. ..- attr(*, "n")= int 3
#>  ..  ..$ shape : num [1:12] 19 19 19 19 19 19 19 19 19 19 ...
#>  ..  ..$ size  : num [1:12] 1.5 1.5 1.5 1.5 1.5 1.5 1.5 1.5 1.5 1.5 ...
#>  ..  ..$ alpha : logi [1:12] NA NA NA NA NA NA ...
#>  ..  ..$ stroke: num [1:12] 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 0.5 ...
#>  @ layout: Classes 'Layout', 'ggproto', 'gg' <ggproto object: Class Layout, gg>
#>     coord: <ggproto object: Class CoordCartesian, Coord, gg>
#>         aspect: function
#>         backtransform_range: function
#>         clip: on
#>         default: TRUE
#>         distance: function
#>         draw_panel: function
#>         expand: TRUE
#>         is_free: function
#>         is_linear: function
#>         labels: function
#>         limits: list
#>         modify_scales: function
#>         range: function
#>         ratio: NULL
#>         render_axis_h: function
#>         render_axis_v: function
#>         render_bg: function
#>         render_fg: function
#>         reverse: none
#>         setup_data: function
#>         setup_layout: function
#>         setup_panel_guides: function
#>         setup_panel_params: function
#>         setup_params: function
#>         train_panel_guides: function
#>         transform: function
#>         super:  <ggproto object: Class CoordCartesian, Coord, gg>
#>     coord_params: list
#>     facet: <ggproto object: Class FacetNull, Facet, gg>
#>         attach_axes: function
#>         attach_strips: function
#>         compute_layout: function
#>         draw_back: function
#>         draw_front: function
#>         draw_labels: function
#>         draw_panel_content: function
#>         draw_panels: function
#>         finish_data: function
#>         format_strip_labels: function
#>         init_gtable: function
#>         init_scales: function
#>         map_data: function
#>         params: list
#>         set_panel_size: function
#>         setup_data: function
#>         setup_panel_params: function
#>         setup_params: function
#>         shrink: TRUE
#>         train_scales: function
#>         vars: function
#>         super:  <ggproto object: Class FacetNull, Facet, gg>
#>     facet_params: list
#>     finish_data: function
#>     get_scales: function
#>     layout: data.frame
#>     map_position: function
#>     panel_params: list
#>     panel_scales_x: list
#>     panel_scales_y: list
#>     render: function
#>     render_labels: function
#>     reset_scales: function
#>     resolve_label: function
#>     setup: function
#>     setup_panel_guides: function
#>     setup_panel_params: function
#>     train_position: function
#>     super:  <ggproto object: Class Layout, gg> 
#>  @ plot  : <ggplot2::ggplot>
#>  .. @ data       : 'data.frame': 12 obs. of  10 variables:
#>  .. .. $ n           : num  30 90 270 550 30 90 270 550 30 90 ...
#>  .. .. $ d           : Factor w/ 3 levels "0.2","0.5","0.8": 1 1 1 1 2 2 2 2 3 3 ...
#>  .. .. $ sig.level   : num  0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.05 ...
#>  .. .. $ power       : num  0.123 0.27 0.629 0.916 0.492 ...
#>  .. .. $ REPLICATIONS: num  2500 2500 2500 2500 2500 2500 2500 2500 2500 2500 ...
#>  .. .. $ SIM_TIME    : num  0.46 0.458 0.49 0.542 0.452 ...
#>  .. .. $ SEED        : int  1295422019 557426564 1496375399 411384912 308352696 320836075 1744667379 690839246 564038893 1811623626 ...
#>  .. .. $ COMPLETED   : chr  "Mon Dec 28 14:00:06 2026" "Mon Dec 28 14:00:07 2026" "Mon Dec 28 14:00:07 2026" "Mon Dec 28 14:00:08 2026" ...
#>  .. .. $ CI.low      : num  0.111 0.253 0.61 0.905 0.473 ...
#>  .. .. $ CI.high     : num  0.137 0.287 0.648 0.927 0.512 ...
#>  .. .. - attr(*, "design_names")=List of 6
#>  .. ..  ..$ design  : chr [1:3] "n" "d" "sig.level"
#>  .. ..  ..$ sim     : chr "power"
#>  .. ..  ..$ bootCI  : chr(0) 
#>  .. ..  ..$ extra   : chr [1:5] "REPLICATIONS" "SIM_TIME" "RAM_USED" "SEED" ...
#>  .. ..  ..$ errors  : chr "ERRORS"
#>  .. ..  ..$ warnings: chr "WARNINGS"
#>  .. .. - attr(*, "ERROR_msg")= tibble [1 × 0] (S3: tbl_df/tbl/data.frame)
#>  Named list()
#>  .. .. - attr(*, "WARNING_msg")= tibble [1 × 0] (S3: tbl_df/tbl/data.frame)
#>  Named list()
#>  .. .. - attr(*, "extra_info")=List of 16
#>  .. ..  ..$ sessionInfo             :List of 2
#>  .. ..  .. ..$ platform:List of 11
#>  .. ..  .. .. ..$ version : chr "R version 4.6.2 (2026-10-29)"
#>  .. ..  .. .. ..$ os      : chr "Ubuntu 26.04.1 LTS"
#>  .. ..  .. .. ..$ system  : chr "x86_64, linux-gnu"
#>  .. ..  .. .. ..$ ui      : chr "X11"
#>  .. ..  .. .. ..$ language: chr "en"
#>  .. ..  .. .. ..$ collate : chr "C"
#>  .. ..  .. .. ..$ ctype   : chr "C.UTF-8"
#>  .. ..  .. .. ..$ tz      : chr "UTC"
#>  .. ..  .. .. ..$ date    : chr "2026-12-28"
#>  .. ..  .. .. ..$ pandoc  : chr "3.8.3 @ /opt/hostedtoolcache/pandoc/3.8.3/x64/ (via rmarkdown)"
#>  .. ..  .. .. ..$ quarto  : chr "NA"
#>  .. ..  .. .. ..- attr(*, "class")= chr [1:2] "platform_info" "list"
#>  .. ..  .. ..$ packages:Classes ‘packages_info’ and 'data.frame':    98 obs. of  11 variables:
#>  .. ..  .. .. ..$ package      : chr [1:98] "abind" "askpass" "audio" "beepr" ...
#>  .. ..  .. .. ..$ ondiskversion: chr [1:98] "1.4.8" "1.2.1" "0.1.13" "2.0.1" ...
#>  .. ..  .. .. ..$ loadedversion: chr [1:98] "1.4-8" "1.2.1" "0.1-13" "2.0.1" ...
#>  .. ..  .. .. ..$ path         : chr [1:98] "/home/runner/work/_temp/Library/abind" "/home/runner/work/_temp/Library/askpass" "/home/runner/work/_temp/Library/audio" "/home/runner/work/_temp/Library/beepr" ...
#>  .. ..  .. .. ..$ loadedpath   : chr [1:98] "/home/runner/work/_temp/Library/abind" "/home/runner/work/_temp/Library/askpass" "/home/runner/work/_temp/Library/audio" "/home/runner/work/_temp/Library/beepr" ...
#>  .. ..  .. .. ..$ attached     : logi [1:98] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>  .. ..  .. .. ..$ is_base      : logi [1:98] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>  .. ..  .. .. ..$ date         : chr [1:98] "2024-09-12" "2024-10-04" "2026-12-09" "2026-11-06" ...
#>  .. ..  .. .. ..$ source       : chr [1:98] "RSPM" "RSPM" "RSPM" "RSPM" ...
#>  .. ..  .. .. ..$ md5ok        : logi [1:98] NA NA NA NA NA NA ...
#>  .. ..  .. .. ..$ library      : Factor w/ 3 levels "/home/runner/work/_temp/Library",..: 1 1 1 1 1 1 1 1 1 1 ...
#>  .. ..  .. ..- attr(*, "class")= chr [1:2] "session_info" "list"
#>  .. ..  ..$ packages                :'data.frame':   2 obs. of  2 variables:
#>  .. ..  .. ..$ packages: chr [1:2] "Spower" "ggplot2"
#>  .. ..  .. ..$ versions: chr [1:2] "0.8.1" "4.0.5"
#>  .. ..  ..$ seeds                   : int 1295422019
#>  .. ..  ..$ stored_Random.seeds_list: NULL
#>  .. ..  ..$ ncores                  : int 1
#>  .. ..  ..$ date_completed          : 'noquote' chr "Mon Dec 28 14:00:06 2026"
#>  .. ..  ..$ total_elapsed_time      : num 0.46
#>  .. ..  ..$ error_seeds             : tibble [0 × 0] (S3: tbl_df/tbl/data.frame)
#>  Named list()
#>  .. ..  ..$ warning_seeds           : tibble [0 × 0] (S3: tbl_df/tbl/data.frame)
#>  Named list()
#>  .. ..  ..$ prepare_seeds           :List of 1
#>  .. ..  .. ..$ : NULL
#>  .. ..  ..$ prepare_error_seeds     : NULL
#>  .. ..  ..$ stored_results          : tibble [2,500 × 4] (S3: tbl_df/tbl/data.frame)
#>  .. ..  .. ..$ n        : num [1:2500] 30 30 30 30 30 30 30 30 30 30 ...
#>  .. ..  .. ..$ d        : num [1:2500] 0.2 0.2 0.2 0.2 0.2 0.2 0.2 0.2 0.2 0.2 ...
#>  .. ..  .. ..$ sig.level: num [1:2500] 0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.05 ...
#>  .. ..  .. ..$ V1       : num [1:2500] 0.227 0.852 0.262 0.16 0.313 ...
#>  .. ..  ..$ log_times               :List of 1
#>  .. ..  .. ..$ : tibble [2,500 × 2] (S3: tbl_df/tbl/data.frame)
#>  .. ..  .. .. ..$ generate: num [1:2500] 0 0 0 0 0 0 0 0 0 0 ...
#>  .. ..  .. .. ..$ analyse : num [1:2500] 0.001 0 0 0 0 ...
#>  .. ..  ..$ fixed_objects           :List of 5
#>  .. ..  .. ..$ sig.level    : num 0.05
#>  .. ..  .. ..$ sig.direction: chr "below"
#>  .. ..  .. ..$ expr         : language p_t.test(n = 30, d = 0.2)
#>  .. ..  .. ..$ pick         : chr(0) 
#>  .. ..  .. ..$ parent_frame :<environment: 0x5652b7b44b98> 
#>  .. ..  ..$ SEED_history            : int 1295422019
#>  .. ..  ..$ power.CI                : num [1, 1:2] 0.111 0.137
#>  .. ..  .. ..- attr(*, "dimnames")=List of 2
#>  .. ..  .. .. ..$ : chr "power"
#>  .. ..  .. .. ..$ : chr [1:2] "CI_2.5" "CI_97.5"
#>  .. .. - attr(*, "Spower_extra")=List of 8
#>  .. ..  ..$ predCI         : num 0.95
#>  .. ..  ..$ conditions     : Design [1 × 4] (S3: Design/tbl_df/tbl/data.frame)
#>  .. ..  .. ..$ n        : num 30
#>  .. ..  .. ..$ d        : num 0.2
#>  .. ..  .. ..$ sig.level: num 0.05
#>  .. ..  .. ..$ power    : logi NA
#>  .. ..  .. ..- attr(*, "out.attrs")=List of 2
#>  .. ..  .. .. ..$ dim     : Named int [1:4] 1 1 1 1
#>  .. ..  .. .. .. ..- attr(*, "names")= chr [1:4] "n" "d" "sig.level" "power"
#>  .. ..  .. .. ..$ dimnames:List of 4
#>  .. ..  .. .. .. ..$ n        : chr "n=30"
#>  .. ..  .. .. .. ..$ d        : chr "d=0.2"
#>  .. ..  .. .. .. ..$ sig.level: chr "sig.level=0.05"
#>  .. ..  .. .. .. ..$ power    : chr "power=NA"
#>  .. ..  .. ..- attr(*, "Design.ID")= int 1
#>  .. ..  ..$ beta_alpha     : NULL
#>  .. ..  ..$ expected       : logi FALSE
#>  .. ..  ..$ elapsed_time   : Named num 0.471
#>  .. ..  .. ..- attr(*, "names")= chr "elapsed"
#>  .. ..  ..$ sig.direction  : chr "below"
#>  .. ..  ..$ select         : NULL
#>  .. ..  ..$ full_conditions: Design [12 × 4] (S3: Design/tbl_df/tbl/data.frame)
#>  .. ..  .. ..$ n        : num [1:12] 30 90 270 550 30 90 270 550 30 90 ...
#>  .. ..  .. ..$ d        : num [1:12] 0.2 0.2 0.2 0.2 0.5 0.5 0.5 0.5 0.8 0.8 ...
#>  .. ..  .. ..$ sig.level: num [1:12] 0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.05 ...
#>  .. ..  .. ..$ power    : num [1:12] NA NA NA NA NA NA NA NA NA NA ...
#>  .. ..  .. ..- attr(*, "out.attrs")=List of 2
#>  .. ..  .. .. ..$ dim     : Named int [1:4] 4 3 1 1
#>  .. ..  .. .. .. ..- attr(*, "names")= chr [1:4] "n" "d" "sig.level" "power"
#>  .. ..  .. .. ..$ dimnames:List of 4
#>  .. ..  .. .. .. ..$ n        : chr [1:4] "n= 30" "n= 90" "n=270" "n=550"
#>  .. ..  .. .. .. ..$ d        : chr [1:3] "d=0.2" "d=0.5" "d=0.8"
#>  .. ..  .. .. .. ..$ sig.level: chr "sig.level=0.05"
#>  .. ..  .. .. .. ..$ power    : chr "power=NA"
#>  .. ..  .. ..- attr(*, "Design.ID")= int [1:12] 1 2 3 4 5 6 7 8 9 10 ...
#>  .. @ layers     : List of 3
#>  .. .. $ geom_ribbon:Classes 'LayerInstance', 'Layer', 'ggproto', 'gg' <ggproto object: Class LayerInstance, Layer, gg>
#>     aes_params: list
#>     compute_aesthetics: function
#>     compute_geom_1: function
#>     compute_geom_2: function
#>     compute_position: function
#>     compute_statistic: function
#>     computed_geom_params: list
#>     computed_mapping: ggplot2::mapping, uneval, gg, S7_object
#>     computed_stat_params: list
#>     constructor: call
#>     data: waiver
#>     draw_geom: function
#>     finish_statistics: function
#>     geom: <ggproto object: Class GeomRibbon, Geom, gg>
#>         aesthetics: function
#>         default_aes: ggplot2::mapping, uneval, gg, S7_object
#>         draw_group: function
#>         draw_key: function
#>         draw_layer: function
#>         draw_panel: function
#>         extra_params: na.rm orientation
#>         handle_na: function
#>         non_missing_aes: 
#>         optional_aes: 
#>         parameters: function
#>         rename_size: TRUE
#>         required_aes: x|y ymin|xmin ymax|xmax
#>         setup_data: function
#>         setup_params: function
#>         use_defaults: function
#>         super:  <ggproto object: Class Geom, gg>
#>     geom_params: list
#>     inherit.aes: TRUE
#>     layer_data: function
#>     layout: NULL
#>     map_statistic: function
#>     mapping: ggplot2::mapping, uneval, gg, S7_object
#>     name: NULL
#>     position: <ggproto object: Class PositionIdentity, Position, gg>
#>         aesthetics: function
#>         compute_layer: function
#>         compute_panel: function
#>         default_aes: ggplot2::mapping, uneval, gg, S7_object
#>         required_aes: 
#>         setup_data: function
#>         setup_params: function
#>         use_defaults: function
#>         super:  <ggproto object: Class Position, gg>
#>     print: function
#>     setup_layer: function
#>     show.legend: NA
#>     stat: <ggproto object: Class StatIdentity, Stat, gg>
#>         aesthetics: function
#>         compute_group: function
#>         compute_layer: function
#>         compute_panel: function
#>         default_aes: ggplot2::mapping, uneval, gg, S7_object
#>         dropped_aes: x_plotlyDomain y_plotlyDomain x_plotlyDomain y_plotlyDom ...
#>         extra_params: na.rm
#>         finish_layer: function
#>         non_missing_aes: 
#>         optional_aes: 
#>         parameters: function
#>         required_aes: 
#>         retransform: TRUE
#>         setup_data: function
#>         setup_params: function
#>         super:  <ggproto object: Class Stat, gg>
#>     stat_params: list
#>     super:  <ggproto object: Class Layer, gg> 
#>  .. .. $ geom_line  :Classes 'LayerInstance', 'Layer', 'ggproto', 'gg' <ggproto object: Class LayerInstance, Layer, gg>
#>     aes_params: list
#>     compute_aesthetics: function
#>     compute_geom_1: function
#>     compute_geom_2: function
#>     compute_position: function
#>     compute_statistic: function
#>     computed_geom_params: list
#>     computed_mapping: ggplot2::mapping, uneval, gg, S7_object
#>     computed_stat_params: list
#>     constructor: call
#>     data: waiver
#>     draw_geom: function
#>     finish_statistics: function
#>     geom: <ggproto object: Class GeomLine, GeomPath, Geom, gg>
#>         aesthetics: function
#>         default_aes: ggplot2::mapping, uneval, gg, S7_object
#>         draw_group: function
#>         draw_key: function
#>         draw_layer: function
#>         draw_panel: function
#>         extra_params: na.rm orientation
#>         handle_na: function
#>         non_missing_aes: linewidth colour linetype
#>         optional_aes: 
#>         parameters: function
#>         rename_size: TRUE
#>         required_aes: x y
#>         setup_data: function
#>         setup_params: function
#>         use_defaults: function
#>         super:  <ggproto object: Class GeomPath, Geom, gg>
#>     geom_params: list
#>     inherit.aes: TRUE
#>     layer_data: function
#>     layout: NULL
#>     map_statistic: function
#>     mapping: NULL
#>     name: NULL
#>     position: <ggproto object: Class PositionIdentity, Position, gg>
#>         aesthetics: function
#>         compute_layer: function
#>         compute_panel: function
#>         default_aes: ggplot2::mapping, uneval, gg, S7_object
#>         required_aes: 
#>         setup_data: function
#>         setup_params: function
#>         use_defaults: function
#>         super:  <ggproto object: Class Position, gg>
#>     print: function
#>     setup_layer: function
#>     show.legend: NA
#>     stat: <ggproto object: Class StatIdentity, Stat, gg>
#>         aesthetics: function
#>         compute_group: function
#>         compute_layer: function
#>         compute_panel: function
#>         default_aes: ggplot2::mapping, uneval, gg, S7_object
#>         dropped_aes: x_plotlyDomain y_plotlyDomain x_plotlyDomain y_plotlyDom ...
#>         extra_params: na.rm
#>         finish_layer: function
#>         non_missing_aes: 
#>         optional_aes: 
#>         parameters: function
#>         required_aes: 
#>         retransform: TRUE
#>         setup_data: function
#>         setup_params: function
#>         super:  <ggproto object: Class Stat, gg>
#>     stat_params: list
#>     super:  <ggproto object: Class Layer, gg> 
#>  .. .. $ geom_point :Classes 'LayerInstance', 'Layer', 'ggproto', 'gg' <ggproto object: Class LayerInstance, Layer, gg>
#>     aes_params: list
#>     compute_aesthetics: function
#>     compute_geom_1: function
#>     compute_geom_2: function
#>     compute_position: function
#>     compute_statistic: function
#>     computed_geom_params: list
#>     computed_mapping: ggplot2::mapping, uneval, gg, S7_object
#>     computed_stat_params: list
#>     constructor: call
#>     data: waiver
#>     draw_geom: function
#>     finish_statistics: function
#>     geom: <ggproto object: Class GeomPoint, Geom, gg>
#>         aesthetics: function
#>         default_aes: ggplot2::mapping, uneval, gg, S7_object
#>         draw_group: function
#>         draw_key: function
#>         draw_layer: function
#>         draw_panel: function
#>         extra_params: na.rm
#>         handle_na: function
#>         non_missing_aes: size shape colour
#>         optional_aes: 
#>         parameters: function
#>         rename_size: FALSE
#>         required_aes: x y
#>         setup_data: function
#>         setup_params: function
#>         use_defaults: function
#>         super:  <ggproto object: Class Geom, gg>
#>     geom_params: list
#>     inherit.aes: TRUE
#>     layer_data: function
#>     layout: NULL
#>     map_statistic: function
#>     mapping: NULL
#>     name: NULL
#>     position: <ggproto object: Class PositionIdentity, Position, gg>
#>         aesthetics: function
#>         compute_layer: function
#>         compute_panel: function
#>         default_aes: ggplot2::mapping, uneval, gg, S7_object
#>         required_aes: 
#>         setup_data: function
#>         setup_params: function
#>         use_defaults: function
#>         super:  <ggproto object: Class Position, gg>
#>     print: function
#>     setup_layer: function
#>     show.legend: NA
#>     stat: <ggproto object: Class StatIdentity, Stat, gg>
#>         aesthetics: function
#>         compute_group: function
#>         compute_layer: function
#>         compute_panel: function
#>         default_aes: ggplot2::mapping, uneval, gg, S7_object
#>         dropped_aes: x_plotlyDomain y_plotlyDomain x_plotlyDomain y_plotlyDom ...
#>         extra_params: na.rm
#>         finish_layer: function
#>         non_missing_aes: 
#>         optional_aes: 
#>         parameters: function
#>         required_aes: 
#>         retransform: TRUE
#>         setup_data: function
#>         setup_params: function
#>         super:  <ggproto object: Class Stat, gg>
#>     stat_params: list
#>     super:  <ggproto object: Class Layer, gg> 
#>  .. @ scales     : Classes 'ScalesList', 'ggproto', 'gg' <ggproto object: Class ScalesList, gg>
#>     add: function
#>     add_defaults: function
#>     add_missing: function
#>     backtransform_df: function
#>     clone: function
#>     find: function
#>     get_scales: function
#>     has_scale: function
#>     input: function
#>     map_df: function
#>     n: function
#>     non_position_scales: function
#>     scales: list
#>     set_palettes: function
#>     train_df: function
#>     transform_df: function
#>     super:  <ggproto object: Class ScalesList, gg> 
#>  .. @ guides     : Classes 'Guides', 'ggproto', 'gg' <ggproto object: Class Guides, gg>
#>     add: function
#>     aesthetics: colour
#>     assemble: function
#>     build: function
#>     draw: function
#>     get_custom: function
#>     get_guide: function
#>     get_params: function
#>     get_position: function
#>     guides: list
#>     merge: function
#>     missing: <ggproto object: Class GuideNone, Guide, gg>
#>         add_title: function
#>         arrange_layout: function
#>         assemble_drawing: function
#>         available_aes: any
#>         build_decor: function
#>         build_labels: function
#>         build_ticks: function
#>         build_title: function
#>         draw: function
#>         draw_early_exit: function
#>         elements: list
#>         extract_decor: function
#>         extract_key: function
#>         extract_params: function
#>         get_layer_key: function
#>         hashables: list
#>         measure_grobs: function
#>         merge: function
#>         override_elements: function
#>         params: list
#>         process_layers: function
#>         setup_elements: function
#>         setup_params: function
#>         train: function
#>         transform: function
#>         super:  <ggproto object: Class GuideNone, Guide, gg>
#>     package_box: function
#>     params: list
#>     print: function
#>     process_layers: function
#>     setup: function
#>     subset_guides: function
#>     train: function
#>     update_params: function
#>     super:  <ggproto object: Class Guides, gg> 
#>  .. @ mapping    : <ggplot2::mapping>List of 4
#>  .. .. $ x     : language ~.data[["n"]]
#>  .. ..  ..- attr(*, ".Environment")=<environment: 0x5652b0efa328> 
#>  .. .. $ y     : language ~.data[["power"]]
#>  .. ..  ..- attr(*, ".Environment")=<environment: 0x5652b0efa328> 
#>  .. .. $ colour: language ~.data[["d"]]
#>  .. ..  ..- attr(*, ".Environment")=<environment: 0x5652b0efa328> 
#>  .. .. $ fill  : language ~.data[["d"]]
#>  .. ..  ..- attr(*, ".Environment")=<environment: 0x5652b0efa328> 
#>  .. .. - attr(*, "class")= chr [1:2] "uneval" "gg"
#>  .. @ theme      : <theme>List of 144
#>  .. .. $ line                            : <ggplot2::element_line>
#>  .. ..  ..@ colour       : chr "black"
#>  .. ..  ..@ linewidth    : num 0.5
#>  .. ..  ..@ linetype     : num 1
#>  .. ..  ..@ lineend      : chr "butt"
#>  .. ..  ..@ linejoin     : chr "round"
#>  .. ..  ..@ arrow        : logi FALSE
#>  .. ..  ..@ arrow.fill   : chr "black"
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ rect                            : <ggplot2::element_rect>
#>  .. ..  ..@ fill         : chr "white"
#>  .. ..  ..@ colour       : chr "black"
#>  .. ..  ..@ linewidth    : num 0.5
#>  .. ..  ..@ linetype     : num 1
#>  .. ..  ..@ linejoin     : chr "round"
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ text                            : <ggplot2::element_text>
#>  .. ..  ..@ family       : chr ""
#>  .. ..  ..@ face         : chr "plain"
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : chr "black"
#>  .. ..  ..@ size         : num 11
#>  .. ..  ..@ hjust        : num 0.5
#>  .. ..  ..@ vjust        : num 0.5
#>  .. ..  ..@ angle        : num 0
#>  .. ..  ..@ lineheight   : num 0.9
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 0points 0points 0points 0points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : logi FALSE
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ title                           : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : NULL
#>  .. ..  ..@ vjust        : NULL
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : NULL
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ point                           : <ggplot2::element_point>
#>  .. ..  ..@ colour       : chr "black"
#>  .. ..  ..@ shape        : num 19
#>  .. ..  ..@ size         : num 1.5
#>  .. ..  ..@ fill         : chr "white"
#>  .. ..  ..@ stroke       : num 0.5
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ polygon                         : <ggplot2::element_polygon>
#>  .. ..  ..@ fill         : chr "white"
#>  .. ..  ..@ colour       : chr "black"
#>  .. ..  ..@ linewidth    : num 0.5
#>  .. ..  ..@ linetype     : num 1
#>  .. ..  ..@ linejoin     : chr "round"
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ geom                            : <ggplot2::element_geom>
#>  .. ..  ..@ ink        : chr "black"
#>  .. ..  ..@ paper      : chr "white"
#>  .. ..  ..@ accent     : chr "#3366FF"
#>  .. ..  ..@ linewidth  : num 0.5
#>  .. ..  ..@ borderwidth: num 0.5
#>  .. ..  ..@ linetype   : int 1
#>  .. ..  ..@ bordertype : int 1
#>  .. ..  ..@ family     : chr ""
#>  .. ..  ..@ fontsize   : num 3.87
#>  .. ..  ..@ pointsize  : num 1.5
#>  .. ..  ..@ pointshape : num 19
#>  .. ..  ..@ colour     : NULL
#>  .. ..  ..@ fill       : NULL
#>  .. .. $ spacing                         : 'simpleUnit' num 5.5points
#>  .. ..  ..- attr(*, "unit")= int 8
#>  .. .. $ margins                         : <ggplot2::margin> 'simpleUnit' num [1:4] 5.5points 5.5points 5.5points 5.5points
#>  .. .. .. - attr(*, "unit")= int 8
#>  .. .. $ aspect.ratio                    : NULL
#>  .. .. $ axis.title                      : NULL
#>  .. .. $ axis.title.x                    : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : NULL
#>  .. ..  ..@ vjust        : num 1
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 2.75points 0points 0points 0points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.title.x.top                : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : NULL
#>  .. ..  ..@ vjust        : num 0
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 0points 0points 2.75points 0points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.title.x.bottom             : NULL
#>  .. .. $ axis.title.y                    : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : NULL
#>  .. ..  ..@ vjust        : num 1
#>  .. ..  ..@ angle        : num 90
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 0points 2.75points 0points 0points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.title.y.left               : NULL
#>  .. .. $ axis.title.y.right              : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : NULL
#>  .. ..  ..@ vjust        : num 1
#>  .. ..  ..@ angle        : num -90
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 0points 0points 0points 2.75points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.text                       : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : chr "#4D4D4DFF"
#>  .. ..  ..@ size         : 'rel' num 0.8
#>  .. ..  ..@ hjust        : NULL
#>  .. ..  ..@ vjust        : NULL
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : NULL
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.text.x                     : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : NULL
#>  .. ..  ..@ vjust        : num 1
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 2.2points 0points 0points 0points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.text.x.top                 : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : NULL
#>  .. ..  ..@ vjust        : num 0
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 0points 0points 2.2points 0points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.text.x.bottom              : NULL
#>  .. .. $ axis.text.y                     : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : num 1
#>  .. ..  ..@ vjust        : NULL
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 0points 2.2points 0points 0points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.text.y.left                : NULL
#>  .. .. $ axis.text.y.right               : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : num 0
#>  .. ..  ..@ vjust        : NULL
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 0points 0points 0points 2.2points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.text.theta                 : NULL
#>  .. .. $ axis.text.r                     : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : num 0.5
#>  .. ..  ..@ vjust        : NULL
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : <ggplot2::margin> 'simpleUnit' num [1:4] 0points 2.2points 0points 2.2points
#>  .. .. .. .. - attr(*, "unit")= int 8
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.ticks                      : <ggplot2::element_line>
#>  .. ..  ..@ colour       : chr "#333333FF"
#>  .. ..  ..@ linewidth    : NULL
#>  .. ..  ..@ linetype     : NULL
#>  .. ..  ..@ lineend      : NULL
#>  .. ..  ..@ linejoin     : NULL
#>  .. ..  ..@ arrow        : logi FALSE
#>  .. ..  ..@ arrow.fill   : chr "#333333FF"
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ axis.ticks.x                    : NULL
#>  .. .. $ axis.ticks.x.top                : NULL
#>  .. .. $ axis.ticks.x.bottom             : NULL
#>  .. .. $ axis.ticks.y                    : NULL
#>  .. .. $ axis.ticks.y.left               : NULL
#>  .. .. $ axis.ticks.y.right              : NULL
#>  .. .. $ axis.ticks.theta                : NULL
#>  .. .. $ axis.ticks.r                    : NULL
#>  .. .. $ axis.minor.ticks.x.top          : NULL
#>  .. .. $ axis.minor.ticks.x.bottom       : NULL
#>  .. .. $ axis.minor.ticks.y.left         : NULL
#>  .. .. $ axis.minor.ticks.y.right        : NULL
#>  .. .. $ axis.minor.ticks.theta          : NULL
#>  .. .. $ axis.minor.ticks.r              : NULL
#>  .. .. $ axis.ticks.length               : 'rel' num 0.5
#>  .. .. $ axis.ticks.length.x             : NULL
#>  .. .. $ axis.ticks.length.x.top         : NULL
#>  .. .. $ axis.ticks.length.x.bottom      : NULL
#>  .. .. $ axis.ticks.length.y             : NULL
#>  .. .. $ axis.ticks.length.y.left        : NULL
#>  .. .. $ axis.ticks.length.y.right       : NULL
#>  .. .. $ axis.ticks.length.theta         : NULL
#>  .. .. $ axis.ticks.length.r             : NULL
#>  .. .. $ axis.minor.ticks.length         : 'rel' num 0.75
#>  .. .. $ axis.minor.ticks.length.x       : NULL
#>  .. .. $ axis.minor.ticks.length.x.top   : NULL
#>  .. .. $ axis.minor.ticks.length.x.bottom: NULL
#>  .. .. $ axis.minor.ticks.length.y       : NULL
#>  .. .. $ axis.minor.ticks.length.y.left  : NULL
#>  .. .. $ axis.minor.ticks.length.y.right : NULL
#>  .. .. $ axis.minor.ticks.length.theta   : NULL
#>  .. .. $ axis.minor.ticks.length.r       : NULL
#>  .. .. $ axis.line                       : <ggplot2::element_blank>
#>  .. .. $ axis.line.x                     : NULL
#>  .. .. $ axis.line.x.top                 : NULL
#>  .. .. $ axis.line.x.bottom              : NULL
#>  .. .. $ axis.line.y                     : NULL
#>  .. .. $ axis.line.y.left                : NULL
#>  .. .. $ axis.line.y.right               : NULL
#>  .. .. $ axis.line.theta                 : NULL
#>  .. .. $ axis.line.r                     : NULL
#>  .. .. $ legend.background               : <ggplot2::element_rect>
#>  .. ..  ..@ fill         : NULL
#>  .. ..  ..@ colour       : logi NA
#>  .. ..  ..@ linewidth    : NULL
#>  .. ..  ..@ linetype     : NULL
#>  .. ..  ..@ linejoin     : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ legend.margin                   : NULL
#>  .. .. $ legend.spacing                  : 'rel' num 2
#>  .. .. $ legend.spacing.x                : NULL
#>  .. .. $ legend.spacing.y                : NULL
#>  .. .. $ legend.key                      : NULL
#>  .. .. $ legend.key.size                 : 'simpleUnit' num 1.2lines
#>  .. ..  ..- attr(*, "unit")= int 3
#>  .. .. $ legend.key.height               : NULL
#>  .. .. $ legend.key.width                : NULL
#>  .. .. $ legend.key.spacing              : NULL
#>  .. .. $ legend.key.spacing.x            : NULL
#>  .. .. $ legend.key.spacing.y            : NULL
#>  .. .. $ legend.key.justification        : NULL
#>  .. .. $ legend.frame                    : NULL
#>  .. .. $ legend.ticks                    : NULL
#>  .. .. $ legend.ticks.length             : 'rel' num 0.2
#>  .. .. $ legend.axis.line                : NULL
#>  .. .. $ legend.text                     : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : 'rel' num 0.8
#>  .. ..  ..@ hjust        : NULL
#>  .. ..  ..@ vjust        : NULL
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : NULL
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ legend.text.position            : NULL
#>  .. .. $ legend.title                    : <ggplot2::element_text>
#>  .. ..  ..@ family       : NULL
#>  .. ..  ..@ face         : NULL
#>  .. ..  ..@ italic       : chr NA
#>  .. ..  ..@ fontweight   : num NA
#>  .. ..  ..@ fontwidth    : num NA
#>  .. ..  ..@ colour       : NULL
#>  .. ..  ..@ size         : NULL
#>  .. ..  ..@ hjust        : num 0
#>  .. ..  ..@ vjust        : NULL
#>  .. ..  ..@ angle        : NULL
#>  .. ..  ..@ lineheight   : NULL
#>  .. ..  ..@ margin       : NULL
#>  .. ..  ..@ debug        : NULL
#>  .. ..  ..@ inherit.blank: logi TRUE
#>  .. .. $ legend.title.position           : NULL
#>  .. .. $ legend.position                 : chr "right"
#>  .. .. $ legend.position.inside          : NULL
#>  .. .. $ legend.direction                : NULL
#>  .. .. $ legend.byrow                    : NULL
#>  .. .. $ legend.justification            : chr "center"
#>  .. .. $ legend.justification.top        : NULL
#>  .. .. $ legend.justification.bottom     : NULL
#>  .. .. $ legend.justification.left       : NULL
#>  .. .. $ legend.justification.right      : NULL
#>  .. .. $ legend.justification.inside     : NULL
#>  .. ..  [list output truncated]
#>  .. .. - attr(*, "class")= chr "gg"
#>  .. .. @ complete: logi TRUE
#>  .. .. @ validate: logi TRUE
#>  .. @ coordinates: Classes 'CoordCartesian', 'Coord', 'ggproto', 'gg' <ggproto object: Class CoordCartesian, Coord, gg>
#>     aspect: function
#>     backtransform_range: function
#>     clip: on
#>     default: TRUE
#>     distance: function
#>     draw_panel: function
#>     expand: TRUE
#>     is_free: function
#>     is_linear: function
#>     labels: function
#>     limits: list
#>     modify_scales: function
#>     range: function
#>     ratio: NULL
#>     render_axis_h: function
#>     render_axis_v: function
#>     render_bg: function
#>     render_fg: function
#>     reverse: none
#>     setup_data: function
#>     setup_layout: function
#>     setup_panel_guides: function
#>     setup_panel_params: function
#>     setup_params: function
#>     train_panel_guides: function
#>     transform: function
#>     super:  <ggproto object: Class CoordCartesian, Coord, gg> 
#>  .. @ facet      : Classes 'FacetNull', 'Facet', 'ggproto', 'gg' <ggproto object: Class FacetNull, Facet, gg>
#>     attach_axes: function
#>     attach_strips: function
#>     compute_layout: function
#>     draw_back: function
#>     draw_front: function
#>     draw_labels: function
#>     draw_panel_content: function
#>     draw_panels: function
#>     finish_data: function
#>     format_strip_labels: function
#>     init_gtable: function
#>     init_scales: function
#>     map_data: function
#>     params: list
#>     set_panel_size: function
#>     setup_data: function
#>     setup_panel_params: function
#>     setup_params: function
#>     shrink: TRUE
#>     train_scales: function
#>     vars: function
#>     super:  <ggproto object: Class FacetNull, Facet, gg> 
#>  .. @ layout     : Classes 'Layout', 'ggproto', 'gg' <ggproto object: Class Layout, gg>
#>     coord: NULL
#>     coord_params: list
#>     facet: NULL
#>     facet_params: list
#>     finish_data: function
#>     get_scales: function
#>     layout: NULL
#>     map_position: function
#>     panel_params: NULL
#>     panel_scales_x: NULL
#>     panel_scales_y: NULL
#>     render: function
#>     render_labels: function
#>     reset_scales: function
#>     resolve_label: function
#>     setup: function
#>     setup_panel_guides: function
#>     setup_panel_params: function
#>     train_position: function
#>     super:  <ggproto object: Class Layout, gg> 
#>  .. @ labels     : <ggplot2::labels>List of 8
#>  .. .. $ x     : chr "n"
#>  .. .. $ y     : chr "Power"
#>  .. .. $ title : chr "Power Curve"
#>  .. .. $ colour: chr "d"
#>  .. .. $ fill  : chr "d"
#>  .. .. $ ymin  : chr "CI.low"
#>  .. .. $ ymax  : chr "CI.high"
#>  .. .. $ alt   : chr ""
#>  .. .. - attr(*, "class")= chr "gg"
#>  .. @ meta       : list()
#>  .. @ plot_env   : <environment: 0x5652b0efa328> 

df <- build$plot$data
head(df)
#>               n   d sig.level  power REPLICATIONS SIM_TIME       SEED
#> CONDITION_1  30 0.2      0.05 0.1232         2500    0.460 1295422019
#> CONDITION_2  90 0.2      0.05 0.2696         2500    0.458  557426564
#> CONDITION_3 270 0.2      0.05 0.6292         2500    0.490 1496375399
#> CONDITION_4 550 0.2      0.05 0.9164         2500    0.542  411384912
#> CONDITION_5  30 0.5      0.05 0.4924         2500    0.452  308352696
#> CONDITION_6  90 0.5      0.05 0.9232         2500    0.465  320836075
#>                            COMPLETED    CI.low   CI.high
#> CONDITION_1 Mon Dec 28 14:00:06 2026 0.1108915 0.1366647
#> CONDITION_2 Mon Dec 28 14:00:07 2026 0.2525685 0.2873385
#> CONDITION_3 Mon Dec 28 14:00:07 2026 0.6100813 0.6479223
#> CONDITION_4 Mon Dec 28 14:00:08 2026 0.9049008 0.9266215
#> CONDITION_5 Mon Dec 28 14:00:08 2026 0.4728293 0.5119940
#> CONDITION_6 Mon Dec 28 14:00:09 2026 0.9121008 0.9330006
ggplot(df, aes(n, power, linetype=d)) + geom_line()


# vary three arguments (third uses facet_wrap ... any more than that and
#   you're on your own!)
p_t.test() |> SpowerCurve(n=c(30, 90, 270, 550),
                         d=c(.2, .5, .8),
                         var.equal=c(FALSE, TRUE))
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

########################################

# If objects were precomputed using SpowerBatch() then
#  these can be plotted instead
p_t.test(d=0.2) |>
  SpowerBatch(n=c(30, 90, 270, 550), replications=1000) -> nbatch
nbatch
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1    30   0.2      0.05 NA   
#> 
#> Estimate of power: 0.092
#> 95% Confidence Interval: [0.076, 0.112]
#> Execution time (H:M:S): 00:00:00
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1    90   0.2      0.05 NA   
#> 
#> Estimate of power: 0.273
#> 95% Confidence Interval: [0.246, 0.301]
#> Execution time (H:M:S): 00:00:00
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1   270   0.2      0.05 NA   
#> 
#> Estimate of power: 0.627
#> 95% Confidence Interval: [0.597, 0.656]
#> Execution time (H:M:S): 00:00:00
#> 
#> ── Spower Results ──────────────────────────────────────────────────────────────
#> 
#> Design conditions:
#> 
#> # A tibble: 1 × 4
#>       n     d sig.level power
#>   <dbl> <dbl>     <dbl> <lgl>
#> 1   550   0.2      0.05 NA   
#> 
#> Estimate of power: 0.897
#> 95% Confidence Interval: [0.877, 0.914]
#> Execution time (H:M:S): 00:00:00
as.data.frame(nbatch)
#>     n   d sig.level power    CI_2.5   CI_97.5
#> 1  30 0.2      0.05 0.092 0.0756139 0.1115087
#> 2  90 0.2      0.05 0.273 0.2462959 0.3014414
#> 3 270 0.2      0.05 0.627 0.5965940 0.6564340
#> 4 550 0.2      0.05 0.897 0.8766164 0.9143452

# plot the results, but avoid further computations
SpowerCurve(batch=nbatch)
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula
#> Warning: No method asJSON S3 class: formula


##################
# estimate n at constant power while varying three inputs:

# d (x-axis), alternative (colour), and allocation ratio n2_n1 (facets)
p_t.test(n=NA) |>
   SpowerCurve(d=c(.3, .5, .8), alternative=c('two.sided', 'greater'),
         n2_n1=c(1, 2), power=.80, interval=c(10, 500))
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

# }
```
