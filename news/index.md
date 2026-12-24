# Changelog

## Spower 0.8

CRAN release: 2026-12-11

- [`update()`](https://rdrr.io/r/stats/update.html) no longer defaults
  to `sig.level = .05`. Exactly one of `sig.level` or `beta_alpha` must
  now be supplied; a bare `update(out)` is an error. Supplying
  `sig.level` to a compromise analysis converts it to a
  prospective/post-hoc result at that `sig.level`

- [`SE_r.cat()`](https://philchalmers.github.io/Spower/reference/p_r.cat.md)
  is now exported. It simulates the standard error of the
  polychoric/polyserial correlation under the null hypothesis once per
  design condition. `p_r.cat(..., score = TRUE)` uses it by default

- [`p_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md)
  and
  [`gen_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md)
  gain `r_pre_post`, the correlation between time points when
  `type = 'paired'` (default 0, as before).
  [`p_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md)
  also gains `dz` to specify the effect size of the difference scores
  directly

- [`SpowerCurve()`](https://philchalmers.github.io/Spower/reference/Spower.md)
  at constant `power` now plots the second and third varying inputs with
  colour and facets, as when `power = NA`. Previously only the first
  input was used, and could be a fixed input from the expression

- [`p_var.test()`](https://philchalmers.github.io/Spower/reference/p_var.test.md)
  gains `test = 'F'`. The default (`test = NULL`) uses the F-test for
  two groups and Levene’s test for three or more; Levene and Bartlett
  are now also available for two groups

- [`p_glm()`](https://philchalmers.github.io/Spower/reference/p_glm.md)
  and
  [`gen_glm()`](https://philchalmers.github.io/Spower/reference/p_glm.md)
  now generate data for [`Gamma()`](https://rdrr.io/r/stats/family.html)
  (with the new `dispersion` argument; shape = `1/dispersion`) and
  `MASS::negative.binomial(theta)` families. Negative binomial models
  are analysed with
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html). Other
  families can be used by adding a `sample` function to the family
  object

- [`p_r()`](https://philchalmers.github.io/Spower/reference/p_r.md) with
  `rho != 0` now uses method-specific Fisher-z standard errors for
  Spearman (`1.06/(n-3)`) and Kendall (`0.437/(n-4)`), with `rho`
  interpreted on the scale of `method`

- [`p_mediation()`](https://philchalmers.github.io/Spower/reference/p_mediation.md)
  gains `method = 'boot'` (percentile bootstrap) and `method = 'MC'`
  (Monte Carlo) tests of the indirect effect, with the number of draws
  set by the new `R` argument. The default remains `'wald'`

### Bug fixes

- [`update()`](https://rdrr.io/r/stats/update.html) now computes the
  power confidence interval at the stored `predCI` level (it previously
  depended on the new `sig.level`), and recomputes it at the compromise
  solution when `beta_alpha` is given

- [`p_r()`](https://philchalmers.github.io/Spower/reference/p_r.md) with
  `rho != 0` now respects `alternative`

- [`p_r.cat()`](https://philchalmers.github.io/Spower/reference/p_r.cat.md)
  validates `alternative`, and its score test now uses `gen_fun` and
  `...` when computing the null SE

- [`p_slr()`](https://philchalmers.github.io/Spower/reference/p_slr.md)
  now honours `return_analysis` and `beta0`.

- [`gen_anova.test()`](https://philchalmers.github.io/Spower/reference/p_anova.test.md)
  and
  [`gen_t.test()`](https://philchalmers.github.io/Spower/reference/p_t.test.md)
  default `sds` to 1 when only `means` are supplied
