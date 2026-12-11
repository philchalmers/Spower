# Spower 0.8

- `update()` no longer defaults to `sig.level = .05`. Exactly one of
  `sig.level` or `beta_alpha` must now be supplied; a bare `update(out)`
  is an error. Supplying `sig.level` to a compromise analysis converts it
  to a prospective/post-hoc result at that `sig.level`

- `SE_r.cat()` is now exported. It simulates the standard error of the
  polychoric/polyserial correlation under the null hypothesis once per
  design condition. `p_r.cat(..., score = TRUE)` uses it by default

- `p_t.test()` and `gen_t.test()` gain `r_pre_post`, the correlation between
  time points when `type = 'paired'` (default 0, as before). `p_t.test()` also
  gains `dz` to specify the effect size of the difference scores directly

- `SpowerCurve()` at constant `power` now plots the second and third varying
  inputs with colour and facets, as when `power = NA`. Previously only the
  first input was used, and could be a fixed input from the expression

- `p_var.test()` gains `test = 'F'`. The default (`test = NULL`) uses the
  F-test for two groups and Levene's test for three or more; Levene and
  Bartlett are now also available for two groups

- `p_glm()` and `gen_glm()` now generate data for `Gamma()` (with the new
  `dispersion` argument; shape = `1/dispersion`) and
  `MASS::negative.binomial(theta)` families. Negative binomial models are
  analysed with `MASS::glm.nb()`. Other families can be used by adding a
  `sample` function to the family object

- `p_r()` with `rho != 0` now uses method-specific Fisher-z standard errors
  for Spearman (`1.06/(n-3)`) and Kendall (`0.437/(n-4)`), with `rho`
  interpreted on the scale of `method`

- `p_mediation()` gains `method = 'boot'` (percentile bootstrap) and
  `method = 'MC'` (Monte Carlo) tests of the indirect effect, with the number
  of draws set by the new `R` argument. The default remains `'wald'`

## Bug fixes

- `update()` now computes the power confidence interval at the stored
  `predCI` level (it previously depended on the new `sig.level`), and
  recomputes it at the compromise solution when `beta_alpha` is given

- `p_r()` with `rho != 0` now respects `alternative` 

- `p_r.cat()` validates `alternative`, and its score test now uses
  `gen_fun` and `...` when computing the null SE

- `p_slr()` now honours `return_analysis` and `beta0`.

- `gen_anova.test()` and `gen_t.test()` default `sds` to 1 when only
  `means` are supplied

