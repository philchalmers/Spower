# Planning a study with power curves and uncertain effect sizes

Sample size planning is often presented as a single calculation: plug in
an effect size, ask for 80% power, and report the $`n`$. In practice
it’s messier than that. The effect size is uncertain, several sample
sizes may be feasible, and the simulation results themselves contain
sampling error. This vignette goes through some tools for each of these
issues, using a two-group comparison where we think $`d=.4`$ is
plausible.

## Power curves

### Power across sample sizes

A power curve shows how much you gain or lose by changing the sample
size. The `target.power` argument marks the power levels of interest.

``` r

curve.n <- p_t.test(d=.4) |> 
    SpowerCurve(n=seq(25, 200, by=25), target.power=c(.80, .90))
curve.n
```

![](Spower_planning_files/figure-html/unnamed-chunk-5-1.png)

The curve is steep at first and then flattens out, so each additional
gain in power costs more participants than the last. This is useful to
know when resources are limited. The shaded region is the 95% confidence
interval for each estimate; note that
[`SpowerCurve()`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md)
uses 2,500 replications per point by default, as it’s mainly intended
for visualization.

### Power across effect sizes

Varying a second input shows what happens if the effect size we assumed
is wrong.

``` r

curve.nd <- p_t.test() |> 
    SpowerCurve(n=seq(25, 200, by=25), d=c(.3, .4, .5), target.power=.80)
curve.nd
```

![](Spower_planning_files/figure-html/unnamed-chunk-7-1.png)

A study with $`n=100`$ per group is fine for $`d=.4`$ and has power to
spare for $`d=.5`$, but is clearly underpowered if the effect is really
$`d=.3`$.

### Sample size across effect sizes

We can also turn the question around by fixing the power and solving for
`n` at each effect size, in which case an `interval` is required.

``` r

curve.solve <- p_t.test(n=NA) |> 
    SpowerCurve(d=c(.3, .4, .5, .6), power=.80, interval=c(20, 400))
curve.solve
```

![](Spower_planning_files/figure-html/unnamed-chunk-9-1.png)

The required sample size is roughly proportional to $`1/d^2`$, so small
changes to an already small effect get expensive quickly.

## Uncertain effect sizes

The curves above show that the answer depends on $`d`$, but they say
nothing about how plausible each value is. If you’re able to describe
this uncertainty with a distribution then it can be included in the
power analysis directly.

Suppose previous studies suggest that $`d`$ is around .4, with a
standard error of about .1. In `Spower` all this takes is a function
that draws one value each time it’s called.

``` r

d_prior <- function() rnorm(1, mean=.4, sd=.1)
d_prior()
```

    ## [1] 0.5370958

``` r

d_prior()
```

    ## [1] 0.3435302

Replacing the constant with `d_prior()` draws a new effect size for
every simulated study. The result is *expected power* (also called
assurance), which is just the average power over the prior distribution.

``` r

fixed <- p_t.test(n=100, d=.4) |> Spower()
fixed
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 4
    ##       n     d sig.level power
    ##   <dbl> <dbl>     <dbl> <lgl>
    ## 1   100   0.4      0.05 NA   
    ## 
    ## Estimate of power: 0.807
    ## 95% Confidence Interval: [0.799, 0.815]
    ## Execution time (H:M:S): 00:00:02

``` r

expected <- p_t.test(n=100, d=d_prior()) |> Spower()
expected
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 4
    ##       n       d sig.level power
    ##   <dbl>   <dbl>     <dbl> <lgl>
    ## 1   100 0.24971      0.05 NA   
    ## 
    ## Estimate of power: 0.762
    ## 95% Confidence Interval: [0.754, 0.770]
    ## Execution time (H:M:S): 00:00:02

(The value of `d` shown in the design conditions is a single draw from
`d_prior()`. It’s not the value used throughout the simulation, so you
can ignore it.)

Expected power is lower here than the power at the average effect size.
This is because, when power is above one half, an effect that is smaller
than expected hurts power more than an equally larger effect helps it.
(In small studies, where power is low, the opposite can happen.) The
sample size needed for 80% *expected* power is therefore larger as well.

``` r

fixed.n <- p_t.test(n=interval(20, 500), d=.4) |> Spower(power=.80)
fixed.n
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 4
    ##       n     d sig.level power
    ##   <dbl> <dbl>     <dbl> <dbl>
    ## 1    NA   0.4      0.05   0.8
    ## 
    ## Estimate of n: 98.8
    ## 95% Confidence Interval: [97.9, 99.6]
    ## Execution time (H:M:S): 00:00:16

``` r

expected.n <- p_t.test(n=interval(20, 500), d=d_prior()) |> Spower(power=.80)
expected.n
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 4
    ##       n       d sig.level power
    ##   <dbl>   <dbl>     <dbl> <dbl>
    ## 1    NA 0.35159      0.05   0.8
    ## 
    ## Estimate of n: 115.3
    ## 95% Confidence Interval: [113.6, 117.1]
    ## Execution time (H:M:S): 00:00:11

### The limits of expected power

The difference gets much larger as the prior gets wider. To see this,
the uncertainty is included below as an argument of a small wrapper
function so that it can be varied in a power curve.

``` r

p_uncertain <- function(n, sd)
    p_t.test(n=n, d=rnorm(1, mean=.4, sd=sd))
```

``` r

curve.prior <- p_uncertain() |> 
    SpowerCurve(n=c(25, 50, 100, 200, 400, 800), sd=c(0, .1, .2, .3), 
                target.power=.80)
curve.prior
```

![](Spower_planning_files/figure-html/unnamed-chunk-21-1.png)

With a vague prior the curve rises very slowly, because some of the
prior is placed on effects so close to zero that no realistic study
could detect them. When `sd=.3` the expected power is still below .90
with 800 participants per group! It’s worth plotting this curve before
solving for `n`, as the solution may be unrealistically large or fall
outside the search interval.

A wide normal prior also puts some probability on negative effects, and
with a two-sided test a significant result in the *wrong* direction
still counts as a success. If that’s not what you want then use a
one-sided test (`alternative='greater'`), for which expected power can
never exceed the prior probability that $`d > 0`$, or have the
experiment return `TRUE` only if the result is significant in the
correct direction. See the vignette *“Type M and Type S errors”* for
more on this topic.

### Guarding against a low-power study

Expected power is an average, so it can hide a considerable chance that
the study is underpowered. An alternative is to ask for a sample size
where the power is at least 80% *with high probability*. As power
increases with $`d`$ (for $`d > 0`$), all this needs is a low quantile
of the prior. For instance, there is an 80% probability that $`d`$ is
greater than

``` r

(d20 <- qnorm(.20, mean=.4, sd=.1))
```

    ## [1] 0.3158379

and the sample size that has 80% power at this value is

``` r

quantile.n <- p_t.test(n=interval(20, 500), d=d20) |> Spower(power=.80)
quantile.n
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 3
    ##       n sig.level power
    ##   <dbl>     <dbl> <dbl>
    ## 1    NA      0.05   0.8
    ## 
    ## Estimate of n: 157.3
    ## 95% Confidence Interval: [155.9, 158.8]
    ## Execution time (H:M:S): 00:00:12

So which one should you use? It depends, as the three sample sizes
answer different questions:

``` r

data.frame(criterion = c('80% power if d = .4 exactly', 
                         '80% expected power',
                         '80% chance that power is at least 80%'),
           n = ceiling(c(fixed.n$n, expected.n$n, quantile.n$n)))
```

    ##                               criterion   n
    ## 1           80% power if d = .4 exactly  99
    ## 2                    80% expected power 116
    ## 3 80% chance that power is at least 80% 158

Whichever you pick, be prepared to justify the prior. Published effect
sizes tend to be overestimates because significant results are more
likely to be published, so centering the prior on a published estimate
without any adjustment is probably optimistic.

## Increasing the precision

Simulation estimates contain Monte Carlo error, which `Spower` reports
as a confidence interval. How precise this needs to be depends on what
it’s for: a few hundred replications are enough to check that your code
runs, while a value going into a grant application deserves more.

### More replications

For a power estimate the approximate half-width of the 95% interval is
$`1.96\sqrt{p(1-p)/R}`$, where $`R`$ is the number of replications. For
a power of .80:

``` r

R <- c(500, 2500, 10000, 50000)
data.frame(replications = R, half.width = 1.96 * sqrt(.8 * .2 / R))
```

    ##   replications  half.width
    ## 1          500 0.035061546
    ## 2         2500 0.015680000
    ## 3        10000 0.007840000
    ## 4        50000 0.003506155

Hence, halving the width requires four times the replications. Rather
than starting over though, you can add more replications to an existing
result with `lastSpower`. The `expected` object above was based on
10,000 replications, so let’s add another 40,000.

``` r

expected2 <- p_t.test(n=100, d=d_prior()) |> 
    Spower(replications=40000, lastSpower=expected)
expected2
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 4
    ##       n       d sig.level power
    ##   <dbl>   <dbl>     <dbl> <lgl>
    ## 1   100 0.35421      0.05 NA   
    ## 
    ## Estimate of power: 0.759
    ## 95% Confidence Interval: [0.755, 0.762]
    ## Execution time (H:M:S): 00:00:09

``` r

expected2$REPLICATIONS  # total used
```

    ## [1] 50000

If you forgot to save the result then
[`getLastSpower()`](https://philchalmers.github.io/Spower/reference/getLastSpower.md)
returns the most recent one.

### More precise solutions

When solving for an input such as `n`, the search stops when the
solution is stable within a tolerance (`predCI.tol`). A previous search
can also be picked up where it left off with `lastSpower`, using a
smaller tolerance and more iterations.

``` r

expected.n2 <- p_t.test(n=interval(20, 500), d=d_prior()) |> 
    Spower(power=.80, lastSpower=expected.n, predCI.tol=.006, maxiter=200)
expected.n2
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 4
    ##       n       d sig.level power
    ##   <dbl>   <dbl>     <dbl> <dbl>
    ## 1    NA 0.55183      0.05   0.8
    ## 
    ## Estimate of n: 115.2
    ## 95% Confidence Interval: [113.9, 116.5]
    ## Execution time (H:M:S): 00:00:36

If it’s easier to say how long you’re prepared to wait, use `wait.time`
instead (not run).

``` r

# search for 5 minutes
p_t.test(n=interval(20, 500), d=d_prior()) |> 
    Spower(power=.80, wait.time='5')
```

### Parallel computing

Setting `parallel = TRUE` spreads the work over multiple cores (not
run).

``` r

p_t.test(n=100, d=d_prior()) |> 
    Spower(replications=500000, parallel=TRUE)
```

Starting up the cores and communicating with them takes a few seconds,
so this pays off for slow experiments or a very large number of
replications, but can actually be slower for quick experiments such as a
$`t`$-test with the default settings. See the vignette *“Writing your
own simulation experiments”* for cases where it helps.

## Reporting the results

For others to be able to reproduce a simulation-based power analysis, be
sure to report:

- the experiment itself (the `p_*` function and its inputs, or the code
  if it was user-defined),
- the assumed effect size or prior, and why you chose it,
- the significance level and the target power, including whether this is
  power at a fixed effect or expected power,
- the number of replications, and the confidence interval for the
  estimate, and
- the version of `Spower` that you used.

I’d also recommend including a power curve, as it lets readers judge the
conclusion under assumptions other than your own.
