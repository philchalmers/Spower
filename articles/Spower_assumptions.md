# Power when assumptions fail

Standard power analyses assume that the data will satisfy the
assumptions of the planned test. Real data often don’t, in which case a
sample size computed under ideal conditions may be too small, or the
test itself may no longer control its Type I error rate. As `Spower`
simulates the data directly, the consequences of the data
generation-analysis misfit can be studied by changing how the data are
generated while leaving the analysis alone.

There are two questions to ask, in this order:

1.  **Is the test still valid?** When the null hypothesis is true, is it
    rejected close to $`\alpha`$ of the time?
2.  **If so, how much power does it have?**

The order matters because the power of a test that rejects too often
under the null is not necessarily meaningful, particularly in the case
of liberal Type I error behaviour (a.k.a. rejecting the null more often
than the target $`\alpha`$). In `Spower` the first question doesn’t
require any new tools: set the effect size to its null value, and the
estimated “power” is the Type I error rate.

``` r

# all assumptions met; should be close to .05
null <- p_t.test(n=30, d=0) |> Spower()
null
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 4
    ##       n     d sig.level power
    ##   <dbl> <dbl>     <dbl> <lgl>
    ## 1    30     0      0.05 NA   
    ## 
    ## Estimate of power: 0.048
    ## 95% Confidence Interval: [0.044, 0.052]
    ## Execution time (H:M:S): 00:00:02

## Changing how the data are generated

Many of the `p_*` functions contain a `gen_fun` argument for supplying a
different data generation function. For
[`p_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md),
for example, this function must

- return a `list` with one (one-sample) or two (two-sample, paired)
  numeric vectors, and
- include `...` in its arguments, as
  [`p_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md)
  also passes arguments that your function may not need.

Any additional arguments your function needs, such as a parameter
controlling skewness, can be given directly to
[`p_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md).
Standard arguments such as `n2_n1` only need to be listed if your
function uses them.

As an example, the following draws scores from a chi-square distribution
that has been standardized to have a mean of 0 and a standard deviation
of 1, and then shifted by $`d`$. The effect size therefore means the
same thing as it does with normal data. Smaller values of `df` give more
skewness ($`\sqrt{8/df}`$).

``` r

rskew <- function(n, df) (rchisq(n, df=df) - df) / sqrt(2*df)

gen_skew <- function(n, d, df, n2_n1=1, type='two.sample', ...){
    group1 <- rskew(n, df=df) + d
    if(type == 'one.sample') return(list(group1))
    group2 <- rskew(n*n2_n1, df=df)
    list(group1, group2)
}
```

It is good practice to check the properties of a new generation function
with a large sample, which is done below.

``` r

dat <- gen_skew(n=100000, d=.5, df=2)
sapply(dat, \(x) c(mean=mean(x), sd=sd(x), skew=mean(scale(x)^3)))
```

    ##           [,1]          [,2]
    ## mean 0.5039292 -0.0006877675
    ## sd   1.0025713  0.9978475875
    ## skew 1.9876934  2.0092387800

## Skewed data

### One-sample tests

The one-sample $`t`$-test (and therefore the paired version too, as this
is just a one-sample test on the difference scores) is known to be
sensitive to skewness in small samples. Below we estimate the Type I
error rate for skewed populations over a range of sample sizes.
[`SpowerCurve()`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md)
really just plots rejection rates, so setting `d=0` and marking the
nominal rate with `target.power` gives a plot of the Type I error rate
instead.

``` r

library(ggplot2)

skew.curve <- p_t.test(d=0, type='one.sample', gen_fun=gen_skew) |> 
    SpowerCurve(n=c(10, 20, 40, 80, 160, 320), df=c(1, 4, 100), 
                target.power=.05, replications=10000) + 
    labs(title='Type I Error Curve', y='Type I error rate')
skew.curve
```

![](Spower_assumptions_files/figure-html/unnamed-chunk-9-1.png)

With near-normal data (`df=100`) the error rate is close to .05 at every
sample size. For the skewed populations it’s too high in small samples,
and approaches the nominal rate as $`n`$ increases, as you’d expect from
the central limit theorem. In the most skewed population (`df=1`) it’s
more than twice the nominal rate at $`n=20`$. The nice thing about this
plot is that it shows how large a sample is “large enough” for a
particular degree of skewness, which no single rule of thumb can tell
you.

### Two-sample tests

When two groups have the *same* skewed shape and equal sizes, most of
the skewness cancels out in the difference between the means.

``` r

skew.two <- p_t.test(n=20, d=0, gen_fun=gen_skew, df=1) |> Spower()
skew.two
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 5
    ##       n     d    df sig.level power
    ##   <dbl> <dbl> <dbl>     <dbl> <lgl>
    ## 1    20     0     1      0.05 NA   
    ## 
    ## Estimate of power: 0.047
    ## 95% Confidence Interval: [0.043, 0.052]
    ## Execution time (H:M:S): 00:00:02

This test doesn’t reject too often, even with severe skewness and only
$`n=20`$ per group. The same population was a serious problem for the
one-sample test though, so be careful about carrying conclusions about
robustness over from one design to another.

## Unequal variances

For two groups the bigger problem is unequal variances combined with
unequal sample sizes. There’s no need for a custom generation function
here, as
[`p_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md)
accepts the standard deviations through `sds`. Below the first group has
$`n=20`$ and the second is either the same size or three times as large,
and Student’s $`t`$-test (`var.equal=TRUE`) is compared with Welch’s
(`var.equal=FALSE`).

``` r

# smaller group has the larger SD
small.sd2 <- p_t.test(n=20, d=0, sds=c(2,1)) |> 
    SpowerBatch(n2_n1=c(1, 3), var.equal=c(TRUE, FALSE))
as.data.frame(small.sd2)

# larger group has the larger SD
large.sd2 <- p_t.test(n=20, d=0, sds=c(1,2)) |> 
    SpowerBatch(n2_n1=c(1, 3), var.equal=c(TRUE, FALSE))
as.data.frame(large.sd2)
```

    ##    n d n2_n1 var.equal sig.level  power     CI_2.5    CI_97.5
    ## 1 20 0     1      TRUE      0.05 0.0539 0.04964284 0.05849976
    ## 2 20 0     3      TRUE      0.05 0.1591 0.15206214 0.16639967
    ## 3 20 0     1     FALSE      0.05 0.0470 0.04302306 0.05132485
    ## 4 20 0     3     FALSE      0.05 0.0505 0.04637814 0.05496707
    ##    n d n2_n1 var.equal sig.level  power      CI_2.5     CI_97.5
    ## 1 20 0     1      TRUE      0.05 0.0518 0.047625802 0.056318414
    ## 2 20 0     3      TRUE      0.05 0.0070 0.005544619 0.008834003
    ## 3 20 0     1     FALSE      0.05 0.0498 0.045706651 0.054239101
    ## 4 20 0     3     FALSE      0.05 0.0512 0.047049864 0.055694813

With equal group sizes both tests are close to .05. With unequal sizes,
however, Student’s test rejects far too often when the smaller group is
more variable, and far too rarely when the larger group is more
variable. Welch’s test stays close to the nominal rate throughout.

So what does Welch’s test cost you when the variances are in fact equal?
This can be checked in the same way.

``` r

welch.cost <- p_t.test(n=20, d=.7, n2_n1=3) |> 
    SpowerBatch(var.equal=c(TRUE, FALSE))
as.data.frame(welch.cost)
```

    ##    n   d n2_n1 var.equal sig.level  power    CI_2.5   CI_97.5
    ## 1 20 0.7     3      TRUE      0.05 0.7618 0.7533514 0.7700476
    ## 2 20 0.7     3     FALSE      0.05 0.7500 0.7414182 0.7583898

Not much, which is one reason Welch’s test is often recommended as the
default.

### More than two groups

The same idea applies to the one-way ANOVA.
[`p_anova.test()`](https://philchalmers.github.io/Spower/reference/p_anova.test.md)
accepts `means`, `sds` and `n.ratios`, so setting the means to be equal
gives the null condition. Below, the smallest group is also the most
variable.

``` r

anova.null <- p_anova.test(n=15, k=3, n.ratios=c(1,2,3), 
                           means=c(0,0,0), sds=c(3,2,1)) |> 
    SpowerBatch(var.equal=c(TRUE, FALSE))
as.data.frame(anova.null)
```

    ##    n k var.equal sig.level  power     CI_2.5    CI_97.5
    ## 1 15 3      TRUE      0.05 0.1639 0.15677382 0.17128431
    ## 2 15 3     FALSE      0.05 0.0538 0.04954675 0.05839593

As in the two-group case the classical test is too liberal, while the
Welch version stays close to .05.

## Choosing between tests

Suppose we expect the outcome to be strongly skewed in both groups
(e.g., response times), with the treatment shifting the distribution. Is
the $`t`$-test still a sensible choice, or would the Wilcoxon rank-sum
test be better? To find out, we can write a small experiment that
returns a named vector so that both tests are evaluated on the same
datasets.

``` r

p_compare <- function(n, d, df){
    dat <- gen_skew(n=n, d=d, df=df)
    c(wilcoxon = wilcox.test(dat[[1]], dat[[2]])$p.value,
      welch    = t.test(dat[[1]], dat[[2]])$p.value)
}
```

As before, validity first, then power.

``` r

compare.null <- p_compare(n=50, d=0, df=2) |> Spower()
compare.null
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 6
    ##       n     d    df sig.level power.wilcoxon power.welch
    ##   <dbl> <dbl> <dbl>     <dbl> <lgl>          <lgl>      
    ## 1    50     0     2      0.05 NA             NA         
    ## 
    ## Estimate of power.wilcoxon: 0.049
    ## 95% Confidence Interval: [0.045, 0.054]
    ## Estimate of power.welch: 0.049
    ## 95% Confidence Interval: [0.044, 0.053]
    ## Execution time (H:M:S): 00:00:04

``` r

compare <- p_compare(n=50, d=.5, df=2) |> Spower()
compare
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 6
    ##       n     d    df sig.level power.wilcoxon power.welch
    ##   <dbl> <dbl> <dbl>     <dbl> <lgl>          <lgl>      
    ## 1    50   0.5     2      0.05 NA             NA         
    ## 
    ## Estimate of power.wilcoxon: 0.941
    ## 95% Confidence Interval: [0.937, 0.946]
    ## Estimate of power.welch: 0.712
    ## 95% Confidence Interval: [0.703, 0.721]
    ## Execution time (H:M:S): 00:00:04

Both tests are valid here, and the Wilcoxon test is considerably more
powerful. To see what this means in practice, let’s look at the sample
sizes. As the experiment returns two $`p`$-values, `select` indicates
which one to use when solving.

``` r

compare.n <- p_compare(n=interval(10, 150), d=.5, df=2) |> 
    Spower(power=.80, select='wilcoxon')
compare.n
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 5
    ##       n     d    df sig.level power
    ##   <dbl> <dbl> <dbl>     <dbl> <dbl>
    ## 1    NA   0.5     2      0.05   0.8
    ## 
    ## Estimate of n: 32.5
    ## 95% Confidence Interval: [32.2, 32.8]
    ## Execution time (H:M:S): 00:00:18

For reference, the usual calculation for a $`t`$-test with normal data
gives

``` r

power.t.test(delta=.5, power=.80)$n
```

    ## [1] 63.76576

That all said, there are two cautions here worth noting. First, with
normal data (or a large `df`) the advantage disappears, so the choice
should be justified by what is known about the outcome *before* the data
are collected. Second, the Wilcoxon test is not a general remedy for
violated assumptions. It compares the whole distributions rather than
the means, and is itself affected by unequal variances:

``` r

p_wilcox.unequal <- function(n1, n2, sd1, sd2)
    wilcox.test(rnorm(n1, sd=sd1), rnorm(n2, sd=sd2))$p.value
```

``` r

wilcox.unequal <- p_wilcox.unequal(n1=20, n2=60, sd1=2, sd2=1) |> Spower()
wilcox.unequal
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 6
    ##      n1    n2   sd1   sd2 sig.level power
    ##   <dbl> <dbl> <dbl> <dbl>     <dbl> <lgl>
    ## 1    20    60     2     1      0.05 NA   
    ## 
    ## Estimate of power: 0.097
    ## 95% Confidence Interval: [0.092, 0.103]
    ## Execution time (H:M:S): 00:00:03

## Correcting the significance level

If a test is too liberal and there’s no good alternative, a criterion
analysis can be used to find the `sig.level` that gets you back to the
intended error rate. Set the effect to zero, set `power` to the desired
Type I error rate, and solve for `sig.level`. Note that a small
`predCI.tol` is used here as the target is close to 0.

``` r

crit <- p_t.test(n=20, d=0, type='one.sample', gen_fun=gen_skew, df=1) |> 
    Spower(power=.05, sig.level=NA, interval=c(.0001, .10), predCI.tol=.007)
crit
```

    ## 
    ## ── Spower Results ──────────────────────────────────────────────────────────────
    ## 
    ## Design conditions:
    ## 
    ## # A tibble: 1 × 6
    ##       n     d type          df sig.level power
    ##   <dbl> <dbl> <chr>      <dbl>     <dbl> <dbl>
    ## 1    20     0 one.sample     1        NA  0.05
    ## 
    ## Estimate of sig.level: 0.007
    ## 95% Confidence Interval: [0.006, 0.007]
    ## Execution time (H:M:S): 00:00:07

We can then look at the power using this corrected level, and compare it
with the uncorrected value.

``` r

alphas <- c(.05, crit$sig.level)
corrected <- p_t.test(n=20, d=.6, type='one.sample', gen_fun=gen_skew, df=1) |> 
    SpowerBatch(sig.level=alphas)
as.data.frame(corrected)
```

    ##    n   d       type df   sig.level  power    CI_2.5   CI_97.5
    ## 1 20 0.6 one.sample  1 0.050000000 0.9155 0.9098878 0.9207931
    ## 2 20 0.6 one.sample  1 0.006558548 0.4039 0.3943216 0.4135522

The correction is expensive in this example: power drops from about .92
to .40. It’s also only as good as the population you assumed, so I’d
treat this approach as a sensitivity check rather than as a substitute
for a test that is robust in the first place.

## Summary

- Check the Type I error rate with a null effect before reading anything
  into the power.
- Use `gen_fun` to change the population, and arguments such as `sds`
  and `var.equal` where they’re available.
- Standardize custom distributions so that the effect size keeps its
  meaning.
- Robustness depends on the design. Unequal variances with unequal group
  sizes, and skewness in small one-sample or paired designs, are the
  ones to watch out for.
