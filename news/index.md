# Changelog

## Spower 0.8

### Breaking changes

- [`update()`](https://rdrr.io/r/stats/update.html) no longer defaults
  to `sig.level = .05`. Exactly one of `sig.level` or `beta_alpha` must
  now be supplied; a bare `update(out)` is an error. Supplying
  `sig.level` to a compromise analysis converts it to a
  prospective/post-hoc result at that `sig.level`

### New features

- [`SE_r.cat()`](https://philchalmers.github.io/Spower/reference/p_r.cat.md)
  is now exported. It simulates the standard error of the
  polychoric/polyserial correlation under the null hypothesis once per
  design condition. `p_r.cat(..., score = TRUE)` uses it by default

- [`gen_lm.R2()`](https://philchalmers.github.io/Spower/reference/p_lm.R2.md)
  is now exported, and
  [`p_lm.R2()`](https://philchalmers.github.io/Spower/reference/p_lm.R2.md)
  gains a `gen_fun` argument

- [`SpowerBatch()`](https://philchalmers.github.io/Spower/reference/Spower.md)
  and
  [`SpowerCurve()`](https://philchalmers.github.io/Spower/reference/Spower.md)
  gain a `packages` argument, which is passed to
  [`Spower()`](https://philchalmers.github.io/Spower/reference/Spower.md)
  to load packages on parallel workers

- [`SpowerBatch()`](https://philchalmers.github.io/Spower/reference/Spower.md)
  and
  [`SpowerCurve()`](https://philchalmers.github.io/Spower/reference/Spower.md)
  now accept vector `sig.level` inputs

- [`p_var.test()`](https://philchalmers.github.io/Spower/reference/p_var.test.md)
  gains `test = 'F'`. The default (`test = NULL`) uses the F-test for
  two groups and Levene’s test for three or more; Levene and Bartlett
  are now also available for two groups

- [`p_r()`](https://philchalmers.github.io/Spower/reference/p_r.md) with
  `rho != 0` now uses method-specific Fisher-z standard errors for
  Spearman (`1.06/(n-3)`) and Kendall (`0.437/(n-4)`), with `rho`
  interpreted on the scale of `method`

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
