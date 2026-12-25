# Package index

## Power analyses

Estimate power, or solve a missing input, for any simulation experiment

- [`Spower()`](https://philchalmers.github.io/Spower/reference/Spower.md)
  [`print(`*`<Spower>`*`)`](https://philchalmers.github.io/Spower/reference/Spower.md)
  [`as.data.frame(`*`<Spower>`*`)`](https://philchalmers.github.io/Spower/reference/Spower.md)
  [`interval()`](https://philchalmers.github.io/Spower/reference/Spower.md)
  : Simulation-based Power Analyses
- [`SpowerBatch()`](https://philchalmers.github.io/Spower/reference/SpowerBatch.md)
  [`print(`*`<SpowerBatch>`*`)`](https://philchalmers.github.io/Spower/reference/SpowerBatch.md)
  [`as.data.frame(`*`<SpowerBatch>`*`)`](https://philchalmers.github.io/Spower/reference/SpowerBatch.md)
  : Spower evaluations across different combinations
- [`SpowerCurve()`](https://philchalmers.github.io/Spower/reference/SpowerCurve.md)
  : Draw power curve from simulation functions
- [`update(`*`<Spower>`*`)`](https://philchalmers.github.io/Spower/reference/update.md)
  : Update compromise or prospective/post-hoc power analysis without
  re-simulating
- [`getLastSpower()`](https://philchalmers.github.io/Spower/reference/getLastSpower.md)
  : Get previously evaluated Spower execution

## Means

- [`p_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md)
  [`gen_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md)
  : p-value from independent/paired samples t-test simulation
- [`p_anova.test()`](https://philchalmers.github.io/Spower/reference/p_anova.test.md)
  [`gen_anova.test()`](https://philchalmers.github.io/Spower/reference/p_anova.test.md)
  : p-value from one-way ANOVA simulation
- [`p_wilcox.test()`](https://philchalmers.github.io/Spower/reference/p_wilcox.test.md)
  : p-value from Wilcoxon (signed rank) test simulation
- [`p_kruskal.test()`](https://philchalmers.github.io/Spower/reference/p_kruskal.test.md)
  [`gen_kruskal.test()`](https://philchalmers.github.io/Spower/reference/p_kruskal.test.md)
  : p-value from Kruskal-Wallis Rank Sum Test simulation

## Correlations

- [`p_r()`](https://philchalmers.github.io/Spower/reference/p_r.md)
  [`gen_r()`](https://philchalmers.github.io/Spower/reference/p_r.md) :
  p-value from correlation simulation
- [`p_2r()`](https://philchalmers.github.io/Spower/reference/p_2r.md)
  [`gen_2r()`](https://philchalmers.github.io/Spower/reference/p_2r.md)
  : p-value from comparing two or more correlations simulation
- [`p_r.cat()`](https://philchalmers.github.io/Spower/reference/p_r.cat.md)
  [`SE_r.cat()`](https://philchalmers.github.io/Spower/reference/p_r.cat.md)
  : p-value from tetrachoric/polychoric or polyserial

## Regression and mediation

- [`p_slr()`](https://philchalmers.github.io/Spower/reference/p_slr.md)
  [`gen_slr()`](https://philchalmers.github.io/Spower/reference/p_slr.md)
  : p-value from simple linear regression model simulation
- [`p_lm.R2()`](https://philchalmers.github.io/Spower/reference/p_lm.R2.md)
  [`gen_lm.R2()`](https://philchalmers.github.io/Spower/reference/p_lm.R2.md)
  : p-value from global linear regression model simulation
- [`p_glm()`](https://philchalmers.github.io/Spower/reference/p_glm.md)
  [`gen_glm()`](https://philchalmers.github.io/Spower/reference/p_glm.md)
  : p-value from (generalized) linear regression model simulations with
  fixed predictors
- [`p_mediation()`](https://philchalmers.github.io/Spower/reference/p_mediation.md)
  [`gen_mediation()`](https://philchalmers.github.io/Spower/reference/p_mediation.md)
  : p-value from three-variable mediation analysis simulation

## Proportions and contingency tables

- [`p_prop.test()`](https://philchalmers.github.io/Spower/reference/p_prop.test.md)
  [`gen_prop.test()`](https://philchalmers.github.io/Spower/reference/p_prop.test.md)
  : p-value from proportion test simulation
- [`p_mcnemar.test()`](https://philchalmers.github.io/Spower/reference/p_mcnemar.test.md)
  [`gen_mcnemar.test()`](https://philchalmers.github.io/Spower/reference/p_mcnemar.test.md)
  : p-value from McNemar test simulation
- [`p_chisq.test()`](https://philchalmers.github.io/Spower/reference/p_chisq.test.md)
  [`gen_chisq.test()`](https://philchalmers.github.io/Spower/reference/p_chisq.test.md)
  : p-value from chi-squared test simulation

## Variances and distributions

- [`p_var.test()`](https://philchalmers.github.io/Spower/reference/p_var.test.md)
  [`gen_var.test()`](https://philchalmers.github.io/Spower/reference/p_var.test.md)
  : p-value from variance test simulation
- [`p_scale()`](https://philchalmers.github.io/Spower/reference/p_scale.md)
  : p-value from Scale Test simulation
- [`p_mauchly.test()`](https://philchalmers.github.io/Spower/reference/p_mauchly.test.md)
  [`gen_mauchly.test()`](https://philchalmers.github.io/Spower/reference/p_mauchly.test.md)
  [`mauchlys.test()`](https://philchalmers.github.io/Spower/reference/p_mauchly.test.md)
  : p-value from Mauchly's Test of Sphericity simulation
- [`p_ks.test()`](https://philchalmers.github.io/Spower/reference/p_ks.test.md)
  : p-value from Kolmogorov-Smirnov one- or two-sample simulation
- [`p_shapiro.test()`](https://philchalmers.github.io/Spower/reference/p_shapiro.test.md)
  : p-value from Shapiro-Wilk Normality Test simulation

## Confidence interval helpers

For experiments that return TRUE/FALSE instead of a p-value

- [`is.outside_CI()`](https://philchalmers.github.io/Spower/reference/is.outside_CI.md)
  : Evaluate whether parameter is outside a given confidence interval
- [`is.CI_within()`](https://philchalmers.github.io/Spower/reference/is.CI_within.md)
  : Evaluate whether a confidence interval is within a tolerable
  interval
