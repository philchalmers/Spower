# Writing your own simulation experiments

The vignette *“Introduction to the Spower package”* shows how a
one-sample $`t`$-test can be written as a user-defined simulation
experiment. This vignette picks up from there, and works up to designs
where closed-form power equations are awkward or simply don’t exist: a
pretest-posttest trial, a cluster randomised trial, and a longitudinal
trial with random slopes and dropout.

## The recipe

Every simulation experiment passed to
[`Spower()`](https://philchalmers.github.io/Spower/reference/Spower.md)
is just an R function that

1.  accepts the design quantities as arguments (sample sizes, effect
    sizes, variances, and so on),
2.  generates **one** dataset from these arguments,
3.  analyses the dataset the same way you plan to analyse the real data,
    and
4.  returns a $`p`$-value (or a posterior probability, or a `TRUE/FALSE`
    value).

Anything you might want to vary or solve for should be an argument, as
only arguments can be set to `NA` or
[`interval()`](https://philchalmers.github.io/Spower/reference/Spower.md),
or varied in
[`SpowerBatch()`](https://philchalmers.github.io/Spower/reference/SpowerBatch.md)
and
[`SpowerCurve()`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md).
The function can also return a *named vector* of $`p`$-values, in which
case power is estimated for each analysis using the same simulated
datasets. This is handy when you want to compare competing analyses.

Before estimating power it’s worth checking that a new function actually
does what you think it does. Three cheap checks are used throughout this
vignette:

- Run the data generation once with a very large sample, and see whether
  the results match the population values you had in mind.
- Set the effect size to zero. The estimated “power” is then really the
  Type I error rate, and should be close to `sig.level`.
- Compare a special case with a known analytic result, if there is one.

## A pretest-posttest trial

Suppose participants are randomised to a control or treatment group, and
the outcome is measured before and after treatment. The standardized
treatment effect at posttest is $`d`$, and the two measurements
correlate at $`\rho`$. There are three common ways to analyse this:
compare the posttest scores only, compare the change scores, or compare
the posttest scores while controlling for the pretest (ANCOVA).

It’s often convenient to write the data generation as its own function,
as this can then be checked separately.

``` r

gen_prepost <- function(n, d, rho){
    group <- rep(0:1, each=n)
    pre <- rnorm(2*n)
    post <- d*group + rho*pre + rnorm(2*n, sd=sqrt(1 - rho^2))
    data.frame(group, pre, post)
}

p_prepost <- function(n, d, rho){
    dat <- gen_prepost(n=n, d=d, rho=rho)
    p <- function(mod) summary(mod)$coefficients['group', 'Pr(>|t|)']
    c(ancova = p(lm(post ~ pre + group, data=dat)),
      change = p(lm(post - pre ~ group, data=dat)),
      post   = p(lm(post ~ group, data=dat)))
}
```

First, a check on the generated data. With a very large sample the
correlation within each group should be near $`\rho = .6`$, and the
posttest difference near $`d = .4`$.

``` r

dat <- gen_prepost(n=100000, d=.4, rho=.6)
with(subset(dat, group == 1), cor(pre, post))
```

    ## [1] 0.6024027

``` r

with(dat, mean(post[group == 1]) - mean(post[group == 0]))
```

    ## [1] 0.4021471

A single experiment then returns three $`p`$-values.

``` r

p_prepost(n=64, d=.4, rho=.6)
```

    ##      ancova      change        post 
    ## 0.003227014 0.009212723 0.016737794

The second check is the Type I error rate, which we get by setting
$`d=0`$.

``` r

prepost.null <- p_prepost(n=64, d=0, rho=.6) |> Spower()
prepost.null
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 7
    ##       n     d   rho sig.level power.ancova power.change power.post
    ##   <dbl> <dbl> <dbl>     <dbl> <lgl>        <lgl>        <lgl>     
    ## 1    64     0   0.6      0.05 NA           NA           NA        
    ## 
    ## Estimate of power.ancova: 0.051
    ## 95% Confidence Interval: [0.047, 0.056]
    ## Estimate of power.change: 0.051
    ## 95% Confidence Interval: [0.047, 0.056]
    ## Estimate of power.post: 0.051
    ## 95% Confidence Interval: [0.047, 0.055]
    ## Execution time (H:M:S): 00:00:18

All three rates are close to .05, so it’s fair to go ahead and compare
their power.

``` r

prepost <- p_prepost(n=64, d=.4, rho=.6) |> Spower()
prepost
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 7
    ##       n     d   rho sig.level power.ancova power.change power.post
    ##   <dbl> <dbl> <dbl>     <dbl> <lgl>        <lgl>        <lgl>     
    ## 1    64   0.4   0.6      0.05 NA           NA           NA        
    ## 
    ## Estimate of power.ancova: 0.793
    ## 95% Confidence Interval: [0.785, 0.801]
    ## Estimate of power.change: 0.707
    ## 95% Confidence Interval: [0.698, 0.716]
    ## Estimate of power.post: 0.604
    ## 95% Confidence Interval: [0.595, 0.614]
    ## Execution time (H:M:S): 00:00:17

For the third check we can lean on some known results. The ANCOVA
residual variance is $`1-\rho^2`$, so its power should be close to a
two-sample $`t`$-test with an effect size of $`d/\sqrt{1-\rho^2}`$,
while the change score has variance $`2(1-\rho)`$.

``` r

rho <- .6
c(ancova = power.t.test(n=64, delta=.4/sqrt(1 - rho^2))$power,
  change = power.t.test(n=64, delta=.4/sqrt(2*(1 - rho)))$power,
  post   = power.t.test(n=64, delta=.4)$power)
```

    ##    ancova    change      post 
    ## 0.8014586 0.7090238 0.6123720

When solving for a missing input the search has to target a single
analysis, which is picked out with the `select` argument. So, for 80%
power with the ANCOVA, the sample size per group is

``` r

prepost.n <- p_prepost(n=interval(20, 200), d=.4, rho=.6) |> 
    Spower(power=.80, select='ancova')
prepost.n
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 5
    ##       n     d   rho sig.level power
    ##   <dbl> <dbl> <dbl>     <dbl> <dbl>
    ## 1    NA   0.4   0.6      0.05   0.8
    ## 
    ## Estimate of n: 64.5
    ## 95% Confidence Interval: [63.5, 65.3]
    ## Execution time (H:M:S): 00:01:47

## A cluster randomised trial

In a cluster randomised trial whole groups, such as schools or clinics,
are assigned to a condition rather than individual people. Observations
within a cluster are correlated, and the strength of this dependence is
described by the intraclass correlation (ICC): the proportion of the
total variance that lies between clusters.

The function below generates `J` clusters per arm with `m` people in
each, and a total variance of 1 so that `d` keeps its usual
interpretation. Three analyses are compared: a mixed-effects model with
a random intercept for each cluster, a $`t`$-test on the cluster means,
and a naive $`t`$-test that pretends the clustering isn’t there. I’ve
used the `nlme` package for the mixed-effects model as it’s distributed
with R and reports $`p`$-values directly, though `lme4` with `lmerTest`
could be used in the same way.

``` r

gen_cluster <- function(J, m, d, icc){
    cluster <- rep(1:(2*J), each=m)
    group <- rep(0:1, each=J*m)
    u <- rnorm(2*J, sd=sqrt(icc))
    y <- d*group + u[cluster] + rnorm(2*J*m, sd=sqrt(1 - icc))
    data.frame(cluster, group, y)
}

p_cluster <- function(J, m, d, icc){
    dat <- gen_cluster(J=J, m=m, d=d, icc=icc)
    mixed <- nlme::lme(y ~ group, random = ~ 1 | cluster, data=dat)
    means <- colMeans(matrix(dat$y, nrow=m))
    arm <- rep(0:1, each=J)
    c(mixed = summary(mixed)$tTable['group', 'p-value'],
      means = t.test(means ~ arm, var.equal=TRUE)$p.value,
      naive = t.test(y ~ group, data=dat, var.equal=TRUE)$p.value)
}
```

Mixed-effects models are slower to fit than the previous examples, so
it’s a good idea to time a few experiments before committing to a large
run. Multiplying by the number of replications gives a rough idea of the
total time.

``` r

system.time(replicate(100, p_cluster(J=10, m=20, d=.4, icc=.05)))
```

If that’s longer than you’re willing to wait then include
`parallel = TRUE`, which spreads the replications over the available
cores. The functions and objects in your workspace are sent to the cores
automatically.

``` r

cluster.null <- p_cluster(J=10, m=20, d=0, icc=.05) |> 
    Spower(replications=5000, parallel=TRUE)
cluster.null
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 8
    ##       J     m     d   icc sig.level power.mixed power.means power.naive
    ##   <dbl> <dbl> <dbl> <dbl>     <dbl> <lgl>       <lgl>       <lgl>      
    ## 1    10    20     0  0.05      0.05 NA          NA          NA         
    ## 
    ## Estimate of power.mixed: 0.045
    ## 95% Confidence Interval: [0.040, 0.052]
    ## Estimate of power.means: 0.047
    ## 95% Confidence Interval: [0.041, 0.053]
    ## Estimate of power.naive: 0.155
    ## 95% Confidence Interval: [0.145, 0.166]
    ## Execution time (H:M:S): 00:00:16

The naive test rejects a true null hypothesis far too often, even though
the ICC is only .05, so whatever “power” it appears to have isn’t worth
much. The other two analyses are close to the nominal rate, and their
power for $`d=.4`$ is

``` r

cluster <- p_cluster(J=10, m=20, d=.4, icc=.05) |> 
    Spower(replications=5000, parallel=TRUE)
cluster
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 8
    ##       J     m     d   icc sig.level power.mixed power.means power.naive
    ##   <dbl> <dbl> <dbl> <dbl>     <dbl> <lgl>       <lgl>       <lgl>      
    ## 1    10    20   0.4  0.05      0.05 NA          NA          NA         
    ## 
    ## Estimate of power.mixed: 0.763
    ## 95% Confidence Interval: [0.751, 0.774]
    ## Estimate of power.means: 0.764
    ## 95% Confidence Interval: [0.752, 0.776]
    ## Estimate of power.naive: 0.928
    ## 95% Confidence Interval: [0.920, 0.934]
    ## Execution time (H:M:S): 00:00:15

Because the clusters are all the same size, the test of the cluster
means has a known solution to compare with. The variance of a cluster
mean is $`ICC + (1-ICC)/m`$, hence

``` r

power.t.test(n=10, delta=.4, sd=sqrt(.05 + (1 - .05)/20))$power
```

    ## [1] 0.7730718

### More clusters or larger clusters?

With two sample size components there is no single answer to “what
sample size do I need?”, but a power curve that varies both shows the
trade-off nicely. The simpler cluster means analysis is used here as
it’s equivalent for this design, and much faster.

``` r

p_cluster.means <- function(J, m, d, icc){
    dat <- gen_cluster(J=J, m=m, d=d, icc=icc)
    means <- colMeans(matrix(dat$y, nrow=m))
    t.test(means ~ rep(0:1, each=J), var.equal=TRUE)$p.value
}
```

``` r

cluster.curve <- p_cluster.means(d=.4, icc=.05) |> 
    SpowerCurve(J=c(5, 10, 15, 20, 25), m=c(5, 20, 100), target.power=.80)
cluster.curve
```

![](Spower_custom_files/figure-html/unnamed-chunk-23-1.png)

Adding more people to each cluster only gets you so far, because this
does nothing to reduce the between-cluster variance. With only 5
clusters per arm, even 100 people per cluster doesn’t reach 80% power.
Once you’ve settled on a feasible cluster size, the number of clusters
can be solved as usual.

``` r

cluster.J <- p_cluster.means(J=interval(5, 60), m=20, d=.4, icc=.05) |> 
    Spower(power=.80)
cluster.J
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 6
    ##       J     m     d   icc sig.level power
    ##   <dbl> <dbl> <dbl> <dbl>     <dbl> <dbl>
    ## 1    NA    20   0.4  0.05      0.05   0.8
    ## 
    ## Estimate of J: 10.6
    ## 95% Confidence Interval: [10.5, 10.7]
    ## Execution time (H:M:S): 00:00:54

As with any sample size, round the result up. Also, the ICC is rarely
known with much certainty, so it’s worth repeating the analysis for a
range of plausible values.

## A longitudinal trial with dropout

The final example is a bit more involved: a trial where each participant
is measured on several occasions, participants differ in both their
initial level and their rate of change, and some leave the study early.
The effect of interest is the difference between the groups in average
change per occasion (the `time:group` interaction).

The arguments below describe the variability in the starting points
(`sd_int`), in the slopes (`sd_slope`), and in the residuals (`sd_e`).
Anyone still in the study has probability `dropout` of leaving before
each new occasion, after which all of their later scores are missing.

``` r

gen_growth <- function(n, slope, waves=5, dropout=0,
                       sd_int=1, sd_slope=.25, sd_e=1){
    N <- 2*n
    id <- rep(1:N, each=waves)
    time <- rep(0:(waves-1), times=N)
    group <- rep(0:1, each=n*waves)
    b0 <- rnorm(N, sd=sd_int)
    b1 <- rnorm(N, sd=sd_slope)
    y <- b0[id] + (slope*group + b1[id])*time + rnorm(N*waves, sd=sd_e)
    # last occasion observed for each person (everyone has the first)
    last <- if(dropout > 0) pmin(rgeom(N, prob=dropout), waves - 1) else 
        rep(waves - 1, N)
    y[time > last[id]] <- NA
    data.frame(id, time, group, y)
}
```

``` r

head(gen_growth(n=50, slope=.2, dropout=.1), 10)
```

    ##    id time group          y
    ## 1   1    0     0 -1.4600656
    ## 2   1    1     0         NA
    ## 3   1    2     0         NA
    ## 4   1    3     0         NA
    ## 5   1    4     0         NA
    ## 6   2    0     0 -2.6946714
    ## 7   2    1     0 -0.9198162
    ## 8   2    2     0 -1.5480891
    ## 9   2    3     0  0.4876915
    ## 10  2    4     0 -0.8774793

``` r

# proportion observed at each occasion; should be (1 - dropout)^time
dat <- gen_growth(n=50000, slope=.2, dropout=.1)
rbind(observed = with(dat, tapply(!is.na(y), time, mean)),
      expected = .9^(0:4))
```

    ##          0       1       2       3      4
    ## observed 1 0.90032 0.81031 0.72878 0.6559
    ## expected 1 0.90000 0.81000 0.72900 0.6561

Two analyses are compared this time. The first is a mixed-effects model
with random intercepts and slopes, which uses every available
observation. The second only uses the participants who completed the
study, estimates a slope for each person, and compares these slopes with
a $`t`$-test.

``` r

p_growth <- function(n, slope, waves=5, dropout=0, opt='nlminb', ...){
    dat <- gen_growth(n=n, slope=slope, waves=waves, dropout=dropout, ...)

    # mixed-effects model using all available data
    mod <- nlme::lme(y ~ time*group, random = ~ time | id, data=dat,
                     na.action=na.omit, control=nlme::lmeControl(opt=opt))

    # completers only: least-squares slope for each person
    wide <- matrix(dat$y, nrow=waves)
    w <- 1:waves - mean(1:waves)
    slopes <- colSums(wide * w) / sum(w^2)
    arm <- rep(0:1, each=n)
    c(mixed = summary(mod)$tTable['time:group', 'p-value'],
      completers = t.test(slopes ~ arm, var.equal=TRUE)$p.value)
}
```

### Checking for estimation problems

Models like these occasionally fail to converge. When an experiment
results in an error,
[`Spower()`](https://philchalmers.github.io/Spower/reference/Spower.md)
throws that dataset away and draws a new one until the requested number
of replications is reached. The estimate is then conditional on the
model having converged, which can be misleading if failures are common,
and note that the printed output won’t mention that this happened. The
number of discarded datasets is stored in the `ERRORS` column, which
only exists when there was at least one error.

``` r

growth <- p_growth(n=50, slope=.2, dropout=.1) |> 
    Spower(replications=2000, parallel=TRUE)
growth.errors <- growth$ERRORS
growth.errors
```

    ## [1] 66

This is only a small percentage, but in this case it’s easy to avoid by
switching to a different optimizer. This is why `opt` was included as an
argument of the experiment.

``` r

growth <- p_growth(n=50, slope=.2, dropout=.1, opt='optim') |> 
    Spower(replications=2500, parallel=TRUE)
growth
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 7
    ##       n slope dropout opt   sig.level power.mixed power.completers
    ##   <dbl> <dbl>   <dbl> <chr>     <dbl> <lgl>       <lgl>           
    ## 1    50   0.2     0.1 optim      0.05 NA          NA              
    ## 
    ## Estimate of power.mixed: 0.564
    ## 95% Confidence Interval: [0.544, 0.583]
    ## Estimate of power.completers: 0.505
    ## 95% Confidence Interval: [0.486, 0.525]
    ## Execution time (H:M:S): 00:00:38

``` r

is.null(growth$ERRORS)  # TRUE when nothing was discarded
```

    ## Warning: Unknown or uninitialised column: `ERRORS`.

    ## [1] TRUE

If failures are still there after changing the optimizer then think
about what you would do with the real data. For example, if you would
drop the random slope, write this rule into the experiment with
[`try()`](https://rdrr.io/r/base/try.html) so that the power estimate
reflects what you’d actually do.

### The cost of dropout

As before, we check the Type I error rates first, and then look at the
power for increasing amounts of dropout.

``` r

growth.null <- p_growth(n=50, slope=0, dropout=.1, opt='optim') |> 
    Spower(replications=2500, parallel=TRUE)
growth.null
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 7
    ##       n slope dropout opt   sig.level power.mixed power.completers
    ##   <dbl> <dbl>   <dbl> <chr>     <dbl> <lgl>       <lgl>           
    ## 1    50     0     0.1 optim      0.05 NA          NA              
    ## 
    ## Estimate of power.mixed: 0.045
    ## 95% Confidence Interval: [0.038, 0.054]
    ## Estimate of power.completers: 0.052
    ## 95% Confidence Interval: [0.044, 0.061]
    ## Execution time (H:M:S): 00:00:39

``` r

growth.batch <- p_growth(n=50, slope=.2, opt='optim') |> 
    SpowerBatch(dropout=c(0, .05, .1, .2), replications=2500, parallel=TRUE)
```

``` r

# one row per analysis is returned, so keep the first of each
unique(as.data.frame(growth.batch)[c('dropout', 'power.mixed', 'power.completers')])
```

    ##   dropout power.mixed power.completers
    ## 1    0.00      0.7068           0.7008
    ## 3    0.05      0.6172           0.5808
    ## 5    0.10      0.5824           0.4920
    ## 7    0.20      0.4536           0.3380

The two analyses have similar power when everyone completes the study.
As dropout increases both lose power, but the completers analysis takes
the bigger hit because it throws away everyone who was only partially
observed.

### Solving the sample size

Finally, let’s solve for the number of participants per group needed for
80% power given 10% dropout per occasion. The search stops once the
solution is sufficiently stable, though with a slow experiment the
default criterion can take a long time to reach. A larger `predCI.tol`
gives a quicker but less precise answer, which can always be refined
later by passing the result to `lastSpower`.

``` r

growth.n <- p_growth(n=interval(40, 110), slope=.2, dropout=.1, opt='optim') |> 
    Spower(power=.80, select='mixed', predCI.tol=.03, parallel=TRUE)
growth.n
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 6
    ##       n slope dropout opt   sig.level power
    ##   <dbl> <dbl>   <dbl> <chr>     <dbl> <dbl>
    ## 1    NA   0.2     0.1 optim      0.05   0.8
    ## 
    ## Estimate of n: 85.9
    ## 95% Confidence Interval: [84.8, 87.4]
    ## Execution time (H:M:S): 00:03:57

Note that this is the number *recruited*, as the dropout is already part
of the simulation, so there’s no need to inflate the sample size any
further.

Dropout is unrelated to the outcome in this example. If you expect
participants to leave because they’re doing poorly then `gen_growth()`
can be changed so that the probability of leaving depends on the
previous score, in which case the completers analysis may also be
biased. Should you go this route, repeat the Type I error check above.

## Summary

- Make every design quantity that might change an argument, and check
  the function with a large sample, a null effect, and a known result
  before trusting it.
- Return a named vector to compare several analyses on the same data,
  and use `select` to pick one of them when solving for a missing input.
- Time a few experiments first, and use `parallel = TRUE` for the slow
  ones.
- Keep an eye on `ERRORS` whenever the analysis involves iterative
  estimation.
