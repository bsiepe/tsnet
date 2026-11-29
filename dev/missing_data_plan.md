# Plan: estimated process mean and missing-data handling

Status: draft for review. Branch `feature/missing-data` (from `main` at 42f1b4b).
Target: tsnet 0.3.0, CRAN submission before the CRAN winter break
(usually around 20 December), so the workshop in late January can use a CRAN
binary.

Two changes, implemented together because both touch the same Stan code and
need only one regeneration and compile:

1. **Estimated process mean.** Replace "center at the sample mean, no mean
   parameter" by a mean parameter `mu` in all four Stan models.
2. **Missing data.** Missing cells in `data` become parameters, sampled
   jointly with the model parameters.

Questions for reviewers are marked **[Q]** and collected at the end.

### Changes after review 1

- All-missing rows at the start or end are kept (4., Q6).
- Validation compares estimates with the generating parameters after
  back-transforming each replicate with its own shift and scale (6.).
- The listwise-deletion comparator is always fit with the `_beep` model and
  may be infeasible at high missingness; both are now explicit (6.).
- Observed-count and SD checks apply only to regular fits, not prior-only
  fits (3., 4.).
- The prior on `mu` is defined in units of observed SDs in both modes,
  including `center_only = TRUE` (2.).
- The completed data are assembled by a Stan function, so generated
  quantities can use them; `lfo()` and `model_weights()` error for fits with
  missing values (4.).
- The ignorability assumption, the `beep` checks and the rejection of
  infinite values are spelled out (4.). Sensitivity to the initial-value
  prior is checked in validation (6.).

---

## 1. Current state (main, 42f1b4b)

- `stan_gvar()` standardizes each column with `scale()` over all rows
  (sample mean, sample SD with n − 1), or only centers with
  `center_only = TRUE`. Means and SDs are stored in `arguments$center` and
  `arguments$scale`.
- The four models (`VAR_LKJ`, `VAR_LKJ_beep`, `VAR_wishart`,
  `VAR_wishart_beep`) have no intercept or mean: `Y[t] ~ MVN(Beta * Y[t-1], Sigma)`.
  The likelihood conditions on `Y[1]`. The `_beep` models skip transitions
  into the first beep of a day (`beep[t] == min(beep)`).
- `Y` is passed as `array[T] vector[K]`. Stan rejects `NA`, so data with
  missing values fail. The docs say missing data are not supported.
- `log_lik` is computed in generated quantities. It is used only by the
  unexported `forecast()`, `lfo()` and `model_weights()`. The exported
  entry point to forecasting is the experimental `ahead` argument
  (only implemented in `VAR_LKJ_beep`).
- Downstream functions extract `Beta`, `Sigma` and `Rho` by name
  (`stan_fit_convert()`, `check_eigen()`, `compare_gvar()`,
  `simulate()`, `prior_posterior_summary()`), so new parameters do not
  affect them.

## 2. Model

On the transformed data scale (see 3.), for t = 2, ..., T:

    Y[t] - mu = Beta (Y[t-1] - mu) + zeta[t],   zeta[t] ~ MVN(0, Sigma)

`Y` is the completed data: observed values plus the missing-value
parameters `Y_mis`.

Values that are never an outcome of a modeled transition (t = 1, and in the
`_beep` models the first beep of each day) are currently conditioned on. If
they are observed, that stays as it is. If they are missing, they need a
prior, otherwise they are only constrained through the next transition and
the posterior can be improper (e.g. if `Beta` has a zero column):

    Y_mis[i] ~ normal(mu[k], 1)     for missing values at such time points

With standardized data the marginal SD is about 1, so this is weakly
informative (with `center_only = TRUE`, the 1 is replaced by the observed SD
of the variable). The exact alternative would be the stationary distribution
`MVN(mu, G0)`, which needs a K² × K² solve per gradient evaluation and is
undefined for non-stationary draws. **[Q1]**

Two approximations follow from this choice and are documented:

- The prior is independent across variables. At a partially observed time
  point without an incoming transition, the observed values are conditioned
  on and do not inform the missing ones at that time point.
- A missing value at such a time point informs the parameters through the
  next transition, through this prior rather than through data. A long
  initial run of missing beeps adds little because the chain forgets the
  starting prior.

### Prior on mu

    mu[k] ~ normal(prior_Mu_loc[k], prior_Mu_scale[k])

Exposed through `gvar_priors()` as `prior_Mu_loc` (default 0) and
`prior_Mu_scale` (default 1), both vectors of length K. Unlike the priors on
`Beta` and `Sigma`, which are in the units of the model data (raw units with
`center_only = TRUE`), both are always given in **observed SDs relative to
the observed mean**: 0 is the observed mean and 1 is one observed SD of that
variable. With `center_only = TRUE`, R multiplies both by the observed SD
before passing them to Stan. The default then means the same in both modes;
otherwise a prior SD of 1 raw unit would shrink `mu` strongly towards the
observed mean for variables measured on, for example, a 0–100 scale. **[Q2]**

For processes close to a unit root, `mu` is weakly identified; the prior
keeps it finite. This is a property of the model, not a numerical problem.

## 3. Data transformation

- Shift: subtract the observed mean of each column (`na.rm = TRUE`). This is
  a constant shift for numerical stability and to make the prior on `mu`
  scale-free; the mean itself is estimated through `mu`.
- Scale: divide by the observed SD (`na.rm = TRUE`) unless
  `center_only = TRUE`. This only sets the units, and it is what the default
  priors on `Beta`, `Sigma` and `mu` assume.
- `arguments$center` and `arguments$scale` keep recording shift and scale.
- Regular fits: error for columns with fewer than 2 observed values or an
  observed SD of zero, and for infinite values.
- Prior-only fits keep their current behavior: only the dimensions of `data`
  are used, so constant placeholder data and data with `NA` are allowed and
  none of the checks above apply.

Model-based standardized coefficients (per draw, from the model-implied
stationary SD via `gvar_stationary()`) are not part of this change. They
could be added later as an option of `stan_fit_convert()`. **[Q3]**

### Effect on existing results

Complete-data fits change slightly: the uncertainty in `mu` now propagates
into `Beta` and `Sigma`, and the downward small-sample bias of
autoregressive effects from plugging in the sample mean should shrink. This
is a default change for NEWS and will be quantified in the validation (6.).
I propose no option to switch back to fixed centering (one code path,
fewer tests); version 0.2.0 stays installable for reproducing old results.
**[Q4]**

## 4. Missing data

### Input

- `NA` in `data` marks a missing value. Partially and completely missing
  rows are both allowed, including at the start and end of the series. All
  rows are kept, so row indices of imputed values match the input. **[Q6]**
- Assumption, stated in the `stan_gvar()` docs: missingness is ignorable
  (missing completely at random, or at random given the observed data),
  as for any likelihood-based imputation. Missing not at random is not
  handled.
- Missed beeps must be present as rows. If rows are dropped, the model
  treats the remaining rows as consecutive.
- `beep` (currently not validated at all): if given, it must have length
  `nrow(data)` and contain positive integers without `NA`; otherwise error.
  A new day starts where the beep number does not increase. Within a day,
  warn if the beep number increases by more than 1, which suggests dropped
  rows. This also matters with `rmv_overnight = FALSE`, because the
  standard models would then treat the rows around the gap as consecutive.
  False positives are possible if a design numbers beeps by schedule slots
  that are skipped on purpose; the warning text says so. **[Q5]**
- Error for infinite values in observed cells, and for a column with fewer
  than 2 observed values (regular fits only, see 3.).

### Stan side (all four models)

Data block additions:

    int<lower=0> N_mis;                       // number of missing cells
    array[N_mis] int<lower=1, upper=T> mis_t; // time index
    array[N_mis] int<lower=1, upper=K> mis_k; // variable index
    array[N_mis] int<lower=0, upper=1> mis_free; // 1 = no transition into t
    vector[K] prior_Mu_loc;
    vector[K] prior_Mu_scale;

`Y` keeps its type; missing cells are filled with 0 in R. Parameters:
`vector[K] mu; vector[N_mis] Y_mis;`. A user-defined Stan function
`complete_data(Y, Y_mis, mis_t, mis_k)` returns the completed `Y` (O(N_mis)
per call). It is called in the model block and again in generated
quantities, because a local variable of the model block is not visible
there. Storing the completed data as a transformed parameter would also
work, but would save T × K values per draw. The likelihood loop is
unchanged apart from subtracting `mu`.

`mis_free` is computed in R (t = 1, or first beep of a day in the `_beep`
models) so the Stan code does not need the beep logic twice.

`prior_only = 1` skips the likelihood as now and `mu` is sampled from its
prior. In prior-only mode R passes `N_mis = 0`, since the data values are
not used, and `arguments$missing` is an empty data frame.

### log_lik

With imputed values, `log_lik[t]` is the complete-data log-likelihood given
the current draw of `Y_mis`, not the observed-data likelihood that LOO
needs. Since `lfo()`, `model_weights()` and `forecast()` are not exported,
the proposal is:

- keep computing `log_lik` (on the completed data) so nothing breaks,
- document that it is not the observed-data likelihood for fits with
  missing values,
- `lfo.stan_gvar()` (and through it `model_weights()`) errors for fits with
  missing values, as they are reachable via `:::`,
- `stan_gvar(ahead > 0)` errors if `data` has missing values,
- `forecast.stan_gvar()` builds its own Stan data list for `rstan::gqs()`;
  it gets all new data fields (`N_mis = 0` and empty index arrays for
  complete-data fits) and errors for fits with missing data. Fits from
  0.2.0 have no `mu` draws, so the new generated quantities cannot run on
  them; `forecast()` errors for these fits with a message to refit.

The correct observed-data `log_lik` (marginalizing the missing components of
`Y[t]` given `Y[t-1]`) is a follow-up, needed before `lfo()` and
`model_weights()` are exported. **[Q7]**

### Output

- `arguments$missing`: data frame with `time` (row index of the input),
  `variable` and the index into `Y_mis`.
- `arguments$data` keeps `NA` in missing cells (on the transformed scale),
  so it is clear what was observed.
- New exported helper `imputed_values(fit, scale = c("original", "transformed"))`
  returning one row per missing cell with `time`, `variable`, posterior
  mean, SD and 2.5/97.5% quantiles; `"original"` back-transforms with
  `center` and `scale`. For a fit without missing values it returns a data
  frame with these columns and zero rows. It errors for prior-only fits and
  for fits from 0.2.0 or earlier. Draws stay available via
  `rstan::extract(fit$stan_fit, "Y_mis")`. **[Q8]**
- `print()` reports the number of missing values.
- `simulate.tsnet_fit()` adds the drawn `mu` (instead of 0) and still
  returns the transformed scale. A back-transform option is out of scope.

## 5. Backwards compatibility

- Fits created with 0.2.0 or earlier have no `mu` or `Y_mis` draws:
  `simulate()` falls back to `mu = 0`, `imputed_values()` errors with a
  clear message.
- The default priors list gets two new entries. `gvar_priors()`,
  `.check_priors()` and the unknown-name warning are updated; old prior
  lists without them are filled in by `modifyList()` as now.
- `priors_from_fit()` keeps covering only `Beta`. **[Q2]**

## 6. Validation

Script `dev/missing_data_checks.R` (not part of the package), results in
`dev/output/`. Data from `simulate_gvar()` with a fixed truth (K = 3 and
K = 6, moderate and strong autoregression), n_t = 50, 100, 200.

Missingness conditions:

1. none (checks the mean change alone),
2. MCAR cells, 10% and 30%,
3. MCAR whole beeps, 20%,
4. MAR: the probability that a beep is missing depends on the observed
   value of one variable at the previous beep,
5. blocks: runs of 3–5 consecutive missing beeps,
6. `_beep` models: missing first beeps of days, and a missing first row.
   Sensitivity check for Q1: refit with prior SD 2 instead of 1 for missing
   values without an incoming transition and compare the parameter
   estimates.

Methods compared:

- new model;
- old model (0.2.0 behavior, fixed centering) on complete data, as
  reference for condition 1;
- deletion of incomplete transitions. Rows with any missing value are
  dropped, and the fit always uses the `_beep` model with a `beep` vector
  that restarts at 1 after every gap and at every real day boundary. The
  `_beep` model then uses exactly the transitions where both rows are
  complete; the standard models ignore `beep` and would treat rows around a
  gap as consecutive. For conditions without days this comparator is the
  standard model restricted to complete transitions. At high missingness it
  can be infeasible: with K = 6, 30% MCAR cells and n_t = 50, about 0.7
  complete transitions remain on average. Such replications are counted and
  reported as failures, not dropped silently.

Truth. The fitted scale differs per replicate, because each replicate is
shifted by its own observed mean c and divided by its own observed SDs
D (D = I with `center_only`). Exactly, the fitted parameters are
D⁻¹ Beta D, D⁻¹ Sigma D⁻¹ and D⁻¹ (mu − c). The script back-transforms the
posterior draws of each replicate to the generating scale
(Beta = D Beta* D⁻¹, mu = c + D mu*) and compares them with the fixed
generating values. This keeps one estimand per condition; coverage is the
same as when transforming the truth instead, since each element is
multiplied by a constant per replicate. The diagonal of `Beta` and `Rho` are
unaffected by the scaling. The truth from `gvar_stationary()` (population
SDs) is only approximately right here and is not used.

Measures for `Beta`, `Rho` and `mu`: bias, RMSE, 95% coverage, interval
width, with MCSEs; for imputed values: coverage of the true deleted values.
Also divergences, R-hat, ESS and run time. Replications: 100 per cell for
the K = 3 conditions if run time allows, fewer for K = 6, stated in the
output.

Expected results, which decide whether the change ships:

- condition 1: coverage of the new model at least as good as the old one,
  smaller bias in autoregressive effects at n_t = 50;
- conditions 2–6: coverage near 95%, bias no worse than deleting
  incomplete transitions, and in the MAR condition clearly better;
- condition 6: estimates change little between prior SD 1 and 2;
- no increase in divergences, run time below 2× of a complete-data fit at
  30% missingness.

## 7. Tests (testthat)

- index bookkeeping: `mis_t`, `mis_k`, `mis_free` for small hand-built
  inputs, including whole missing rows at the start and end and missing
  first beeps;
- standardization with `NA` (`center`, `scale` from observed values);
  `mu` prior scaling with `center_only = TRUE`;
- input errors: invalid `beep` (`NA`, wrong length, non-integer), empty
  columns, constant columns, infinite values, `ahead > 0` with missing data,
  `lfo()` with missing data, warning for dropped rows;
- prior-only fits with `NA` or constant placeholder data still run, with
  an empty `arguments$missing`;
- Stan-based (`skip_on_cran()`): a fit with missing values runs, returns
  `Y_mis` of the right length, imputed values recover deleted values
  roughly; a complete-data fit recovers `mu` for data with known means;
- `imputed_values()` back-transformation, zero-row result, errors for
  prior-only and old fits;
- old fit objects without `mu` still work in `simulate()`.

## 8. Implementation steps

1. Stan: add `mu`, `complete_data()` and priors to all four models;
   regenerate `stanExports` once (separate commit, as before).
2. R: input checks (`beep`, infinite values, regular fits only),
   transformation with `NA`, index computation, new data fields in
   `stan_gvar()` and `forecast.stan_gvar()`, errors in `lfo.stan_gvar()`
   and `forecast()` for missing-data and old fits.
3. Priors: `prior_Mu_loc`, `prior_Mu_scale` in `gvar_priors()` and docs.
4. Output: `arguments$missing`, `imputed_values()`, `print()`,
   `simulate()` with `mu`.
5. Tests, roxygen docs, NEWS (default change for the mean).
6. Validation script and report; decide on shipping based on 6.
7. R CMD check, draft PR, review.

Rough schedule: steps 1–5 within a day of work, one Stan compile (about
15 minutes) plus possible fixes; validation runs a few hours in the
background; then review. If validation is not convincing by about
12 December, release 0.3.0 without these changes or submit in early January.

## 9. Out of scope

- Observed-data `log_lik`, LOO, `lfo()`, `model_weights()`, forecasting with
  missing data (7.).
- Missing not at random.
- Model-based standardized coefficients (3.).
- Unequal time intervals beyond the existing overnight handling.
- Multilevel models.

## 10. Reference implementations

Look at how `mlts` (and the DSEM literature, e.g. Asparouhov, Hamaker &
Muthén, 2018) handle missing values and initial observations, as a design
check. Reuse code only after checking the license; the plan above does not
depend on it.

## Questions for reviewers

Status after review 1: Q3, Q4, Q6 and Q8 are settled as described in the
text; Q1 gets a sensitivity check; Q2, Q5 and Q7 are revised and open for a
final look.

- **[Q1]** Prior for missing values without an incoming transition:
  `normal(mu, 1)` on the standardized scale, or the stationary distribution?
  Review 1: keep `normal(mu, 1)`, check sensitivity (6.).
- **[Q2]** Prior on `mu`: `normal(0, 1)` in observed SDs relative to the
  observed mean, also with `center_only = TRUE`, user settable via
  `gvar_priors()`? `priors_from_fit()` stays limited to `Beta`.
- **[Q3]** Model-based standardized coefficients: later.
- **[Q4]** Estimated mean as the only behavior; 0.2.0 stays installable for
  reproducing old results; NEWS states the changed estimand.
- **[Q5]** Warn about beep jumps within a day whenever `beep` is given, also
  with `rmv_overnight = FALSE`?
- **[Q6]** All-missing rows at the start and end are kept.
- **[Q7]** Complete-data `log_lik` kept and documented, with `lfo()`,
  `model_weights()` and `forecast()` erroring for missing-data fits?
- **[Q8]** `imputed_values()`, original scale by default, input row indices,
  zero rows for complete data, error for prior-only and old fits.
