# hooke 0.3.3

* `new_cell_count_model(num_threads = )` now uses that many BLAS threads when
  R's BLAS is FlexiBLAS (as in the cluster's R 4.4.1). It used to start 64
  whatever the value, because `RhpcBLASctl::blas_set_num_threads()` does not
  work with FlexiBLAS. On 4 cores that could turn a fit of a few minutes into
  hours.
* After a fit, the BLAS and OpenMP thread counts go back to what they were
  before it. They used to be set to the number of processors, which overrode
  `OPENBLAS_NUM_THREADS` and `OMP_NUM_THREADS`.

# hooke 0.3.1

Fixes to four API bugs. Default calls return what they did before; only a
caller using the argument named below sees a change.

### Changes

* `new_cell_count_set(size_factors = )` now sets the model offset. The size
  factors were checked and then dropped, so the model used Monocle's default
  size factors instead. A model fitted with user size factors before 0.3.1 used
  the defaults: refit it to use yours.
* `estimate_abundances(scale = "log2")` (and
  `estimate_abundances_over_interval(scale = "log2")`) now returns
  `log2_abund_se` and `log2_abund_sd` next to `log2_abund`. Before, it dropped
  every SE and SD column.
* `select_model(models_to_update = )` is no longer ignored. `"reduced"` and
  `"both"` select the reduced network, as every call did before. `"full"` is now
  an error: the full model is a single PLN fit, with no sparsity path to select
  from. Before, it silently updated the reduced model.
* `compare_abundances()`'s error for an unknown `method` no longer lists
  `"size_factors"`, which was never a valid value.

# hooke 0.3.0

The first `DESCRIPTION` version to match a tag: the `0.1.0` and `0.2.0` tags
both shipped `0.0.1`. It collects development versions 0.0.2–0.0.9, described
in detail below. The code behind the Hooke paper revision is tagged
`hooke-revision` (624c70c).

### Changes a caller will notice

* `compare_abundances()` no longer returns `mdfc`. It returns effect-independent
  detectability columns instead: `mdfc80`, `power_at_margin`, the Wald interval
  and `df_resid` (0.0.3). `power_status` and `powered_thresh` were added later
  (0.0.5). Code that reads `mdfc` fails.
* `compare_abundances()`'s `margin` default is now `exp(0.5)`, the 0.5 log-fold
  calling threshold, instead of `2` (0.0.4).
* `decorate_contrast_detectability()` adds the new columns to older tables
  without refitting (0.0.4).
* A standard error with no variance estimate is `NA`, not 0 (0.0.7).
* `new_cell_count_set()` keeps per-sample logical covariates; before, they
  collapsed to `FALSE` (0.0.2).
* `newdata` factor columns are matched to the model's levels before prediction.
  A level the model never saw is now an error, not a silent `NA` row.
* `estimate_abundances_over_interval()` gains `scale` (`log`, `log10`, `log2`,
  `per_1000`).

### Opt-in (default output unchanged)

* `compare_abundances()` (0.0.6) gains:
  * `contrast_se = "covariance"`;
  * a likelihood-ratio test, `test = "lrt_shared"` or `"lrt_diagonal"`;
  * `support_by` and `q_value_groups`.
* `new_cell_count_model(bootstrap_strata = )` draws each bootstrap resample
  within strata, so no resample misses a condition (0.0.8). The default `NULL`
  reproduces PLNmodels' bootstrap.
* `new_cell_count_model(network_breakdown = "truncate")` survives a glasso
  breakdown of the reduced network path (0.0.9).

### Defaults kept

* `num_bootstraps` stays at 10. A change on `main` (Mar 2026) had set it to
  100; it was not carried into this release. Pass `num_bootstraps = 100` with
  `contrast_se = "covariance"`, as recommended in 0.0.6.

# hooke 0.0.9

### Changes

* `new_cell_count_model()` gains `network_breakdown = c("error", "truncate")`
  (default `"error"`: no change; the default can also be set with
  `options(hooke.network_breakdown = "truncate")`).
  The reduced model is a `PLNmodels::PLNnetwork()` path of 30 penalties. With
  few samples and many cell types (a single-timepoint contrast: 15 embryos,
  347 cell types), glasso returns `NA` at the small penalties. PLNmodels then
  leaves that model's fit silently; when it happens on a model's first
  iteration the model has no precision matrix, and `PLNnetwork()` stops after
  fitting every penalty with "attempt to set 'colnames' on an object with less
  than two dimensions". Which iteration the `NA` lands on differs from run to
  run, so the same fit crashes on some runs and not on others (v3.1.1-r1 GENE1
  gata2a,nfatc1: 5 of 6 runs). The bootstrap count plays no part: the reduced
  model is never bootstrapped.
  When the `NA` lands on a later iteration there is no error, but the model's
  covariance is `NA` and its log-likelihood meaningless (+5e7 against about
  -7e3 for intact models), every smaller penalty starts from it, and EBIC
  selects one of these broken models (GENE1 gata2a,nfatc1, both refits).
  With `"truncate"`, the path stops at the first penalty that broke down either
  way; that penalty and every smaller one are dropped with a warning, so model
  selection only sees intact fits. `ccm@info$reduced_network_path` records
  every penalty's status (`converged`, `not_converged`, `glasso_na_exit`,
  `no_precision_matrix`, `not_fitted`), iterations, log-likelihood, edge count
  and whether it was kept. A path that does not break down is fitted by the
  same calls in the same order as before.

# hooke 0.0.7

### Changes

* A standard error whose coefficient has no variance estimate is now `NA`, not
  a number (#65). A bootstrap `vhat` is `NA` for a coefficient in every cell
  group when one resample could not estimate it, e.g. a resample of a small
  design that drew no control (or no perturbed) samples. Hooke replaced that
  `NA` with 0, so the perturbed arm's `log_abund_se` silently equalled the
  control's and, with `contrast_se = "covariance"`, `delta_log_abund_se` was
  exactly 0. Now:
  * `estimate_abundances()` reports `NA` for a prediction that uses such a
    coefficient; predictions that do not use it are unchanged.
  * `compare_abundances()` gives those contrasts an `NA` standard error, CI,
    Wald p-value, `mdfc80`, `power_at_margin` and `observed_power`,
    `contrast_note = "variance_unavailable"` (a new value), and warns once. A
    likelihood-ratio test (`test = "lrt_*"`) does not use `vhat`, so its
    p-values and q-values are unchanged.
  * A model whose `vhat` has no `NA` gives exactly the same output as 0.0.6.
* The chance of such a resample grows with the number of bootstraps, so it
  matters most at the 100 recommended for `contrast_se = "covariance"`, and
  only for small designs: with 7 perturbed and 3 control samples, a fit with
  100 bootstraps has a 94% chance of at least one such resample (25% with 10);
  with 22 or more samples the chance is small.

# hooke 0.0.6

### Changes

* `compare_abundances()` gains opt-in options for how a change is called. Every
  one defaults to the behaviour of 0.0.5, and with the defaults the output is
  unchanged.
  * `contrast_se = "covariance"` takes the standard error of the difference
    from the model's coefficient covariance instead of
    `sqrt(se_x^2 + se_y^2)`. The default treats the two estimates as
    independent, which counts a batch term's uncertainty twice: outside the
    reference batch the error bars come out several times too wide. Use it with
    at least 100 bootstraps; at 10 the standard errors are too noisy.
  * `test = "lrt_shared"` / `"lrt_diagonal"` replace the Wald p-value with a
    likelihood-ratio test of the same contrast, refitting each cell group with
    and without it on its exact Poisson log-normal likelihood. A Wald test
    loses power as a cell group approaches a total loss (its standard error
    grows without limit); a likelihood-ratio test does not. `"lrt_shared"`
    holds each cell group's variance at the fitted model's value,
    `"lrt_diagonal"` estimates one per cell group. `lrt_reference` chooses an
    F (default) or chi-square reference. Only `delta_p_value` and
    `delta_q_value` change; the Wald p-value is kept as `wald_p_value`.
  * `support_by` records a contrast as not tested (`test_status`, `NA` p- and
    q-values) when a condition has no samples or the cell group has no cells in
    either condition.
  * `q_value_groups` restricts multiple-testing correction to the given cell
    groups.
* New columns appear only when the option that produces them is used.

# hooke 0.0.5

### Changes

* `compare_abundances()` and `decorate_contrast_detectability()` now publish
  `power_status` (`"Powered"` / `"Underpowered"`) and `powered_thresh`.
  * `power_status` is `power_at_margin` thresholded at the requested `power`,
    which makes it the exact dual of `mdfc80 <= margin_fold_change`. Three
    downstream copies of this comparison had drifted -- two keyed on `power`
    (observed_power), which is `delta_p_value` restated, so they labelled by
    effect size rather than by precision.
  * `NA` is `"Underpowered"`, never `NA`. A degenerate fit or insufficient df
    means the contrast cannot be certified, and must not be reported as if it
    were; `contrast_note` says which it was.
  * `powered_thresh` records the cutoff behind the label, so the column is
    reproducible from the table alone rather than being a bare assertion --
    the property `mdfc` lacked. New exported `calculate_power_status()`
    reproduces the stored column, or recomputes it at any other cutoff,
    without refitting:
    `calculate_power_status(tbl$power_at_margin, tbl$powered_thresh[1])`.
  * Existing columns are unchanged. Tables written before 0.0.5 gain both
    columns from `decorate_contrast_detectability()`.

# hooke 0.0.4

### Changes

* New `decorate_contrast_detectability()` adds the 0.0.3 detectability columns
  to a contrast table written before they existed, **without refitting the
  model**. Nothing needs re-estimating: `mdfc80`, `power_at_margin` and the Wald
  interval are functions of `delta_log_abund_se`, `alpha`, `df_resid` and a
  declared constant only.
  * `df_resid` is the one value a legacy table lacks. It is recovered exactly
    by inverting `delta_p_value = 2 * pt(-|t|, df)` -- not an approximation.
    Every usable row must agree, since one fit has one residual df; on scatter
    the function refuses rather than guessing, and asks for `df` explicitly.
  * Rows with a degenerate standard error get `NA` and
    `contrast_note = "degenerate_fit"`, matching `compare_abundances()`.
  * `mdfc` and `power` are left untouched, and a table that already carries the
    new columns is returned unchanged unless `overwrite = TRUE`, so the
    function is safe to run mid-migration.

### Breaking changes

* `compare_abundances()`'s `margin` default changes from `2` to `exp(0.5)`
  (1.649-fold). `power_at_margin` and the published `margin_fold_change` change
  for every caller that did not pass `margin` explicitly. `mdfc80` is
  unaffected -- it depends on `power`, not `margin`.
  * The margin is not a free parameter. A caller asking "were we powered to
    see a phenotype here?" is claiming it could have detected a change it
    would have *called* a phenotype, so the margin has to be the calling
    threshold expressed as a fold change. At the 0.5 log-fold cut used
    throughout the zebrafish screens, that is exactly `exp(0.5)`.
  * A margin larger than the calling threshold is not conservative, it is
    wrong in the lenient direction. Against a 0.5 cut, the old `2` default
    certified every row with `mdfc80` in (1.649, 2.0] as adequately powered
    even though its detection limit was worse than the smallest change that
    would have counted -- around 15% of cell types in a representative
    contrast, not a corner case.
  * Callers who want the old behaviour, or who call phenotypes at a different
    threshold, should pass `margin = exp(lfc_cut)` explicitly rather than rely
    on the default. It is derived from that threshold, not chosen alongside it.

# hooke 0.0.3

### Breaking changes

* `compare_abundances()` no longer returns `mdfc`. `calculate_mdfc()` has been
  fixed rather than frozen, and the corrected quantity is published as
  `mdfc80`. The two are **not interchangeable**: the value differs on
  essentially every row, and any threshold chosen against `mdfc` needs
  rechoosing. Code reading `mdfc` now fails loudly rather than silently getting
  a number that means something else.
  * The old value was `exp((z_alpha + z_observed) * SE)`, because a
    `dplyr::mutate()` bound `power = power` to the column created on the line
    above instead of to the formal argument, feeding the observed power in
    where a requested power level belonged. It was understated on most rows,
    smallest exactly where the data are weakest, and `Inf` on the *most*
    significant rows (`qnorm(1) = Inf`) rather than on degenerate ones.
  * `calculate_mdfc()` now takes `df` and `base`, and its `Inf` guard tests the
    standard errors alone. The old guard also tested `power == 0`, so it fired
    only as a side effect of the contamination; with a constant power it would
    have reported a 1-fold detection limit for a degenerate fit. Such rows are
    now `NA`, with the reason in `contrast_note`.
* `calculate_power()` is renamed `calculate_observed_power()`, and the column is
  published as `observed_power`. `power` remains as a **deprecated alias** for
  one release and is bit-identical to 0.0.2.

### Changes

* `compare_abundances()` gains the columns needed to tell "no phenotype" apart
  from "not powered". Every retained column, `power` included, is bit-identical
  to 0.0.2.
  * `mdfc80` -- minimum detectable fold change at the requested `power`: the
    smallest change the contrast could have caught.
  * `power_at_margin` -- power to detect a change of `margin`. The dual of
    `mdfc80`: it fixes the effect size and reports the power, where `mdfc80`
    fixes the power and reports the effect size. Computed exactly, from the
    noncentral t.
  * `margin_fold_change` -- the `margin` used, so the table records what it was
    powered for rather than leaving a reader to guess.
  * `delta_log_abund_lo` / `delta_log_abund_hi` -- Wald confidence interval on
    `delta_log_abund` at level `1 - alpha`.
  * `df_resid` -- residual degrees of freedom. Previously computed and
    discarded, so nothing downstream could rebuild an interval or an
    equivalence test from the published table.
  * `contrast_note` -- why `mdfc80` and `power_at_margin` are `NA`:
    `"degenerate_fit"` or `"insufficient_df"`; `NA` when the row is fine.
* New `margin` argument, the effect size to power against, given as a **fold
  change** (default `2`) so it means the same thing regardless of `log_scale`
  and `convert_scale`. It is converted to the result's log scale internally.
* `mdfc80` and `power_at_margin` are **effect-independent**: functions of
  `delta_log_abund_se`, `alpha`, `df_resid` and a declared constant only, never
  of the observed effect. That is what makes either a fair answer to "were we
  powered to see a phenotype here?", and what makes them safe to filter on.
  Both use t quantiles, matching `delta_p_value`, rather than the normal
  approximation; at 8 residual df the normal approximation understates the
  detectable effect by roughly 15%. Both exponentiate in the base implied by
  `log_scale`/`convert_scale`, where the old `calculate_mdfc()` hardcoded
  `exp()`.
* `observed_power` is retained but should not be used to decide whether a null
  result is meaningful. It substitutes the observed Wald statistic for the true
  effect, which makes it strictly increasing in `|Z|` and so a deterministic
  restatement of `delta_p_value`: `>= 0.8` is exactly `p <= ~0.008`. It does not
  measure precision -- a cell type with a huge standard error and a fluke
  estimate scores high, while a tightly measured genuine null scores the floor.
* `compare_abundances(adjust_q_values = TRUE)` now restricts the correction
  using `power_at_margin` rather than `power`, and warns. Filtering on `power`
  selected rows by their p-value and then adjusted those same p-values, which is
  anti-conservative; `power_at_margin` is effect-independent, so the filter is
  defensible. It still changes what the FDR guarantee covers -- the adequately
  powered subset, not every row tested. The default is unchanged (`FALSE`), and
  it is not enabled in production.

# hooke 0.0.2

### Changes

* Fix per-sample aggregation of logical covariates in `new_cell_count_set()`. A
  logical `colData` column was collapsed with `sum(x) == 1`, so a flag that is
  constant within a sample (for example `knockout`) became `FALSE` for every
  sample and dropped out of downstream models. Logical columns now take a
  majority vote, matching how factor and character columns are collapsed.
  Models fit on data with logical covariates will give different results.
* `subset_ccs()` has a help page again. Its roxygen block was malformed, so the
  exported function had no documentation.

# hooke 0.0.1

Release notes start here. Hooke has not yet had a version bump, so there is no
prior history to document.

When you bump `Version:` in `DESCRIPTION`, add a section above this one:

```
# hooke <new version>

### Changes

* One bullet per user-visible change.
```

Document what a caller would notice — new or removed exported functions, changed
defaults, changed return shapes, bug fixes that alter results. Internal
refactors that leave the API and the numbers alone do not need an entry.
