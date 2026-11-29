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

On the standardized scale the marginal SD is about 1, so this is weakly
informative. The exact alternative would be the stationary distribution
`MVN(mu, G0)`, which needs a K² × K² solve per gradient evaluation and is
undefined for non-stationary draws. **[Q1]**

### Prior on mu

    mu[k] ~ normal(0, prior_Mu_scale)    default prior_Mu_scale = 1

The data are shifted by the observed mean before fitting (see 3.), so 0 is
the sample mean and 1 is one observed SD. Exposed through `gvar_priors()` as
`prior_Mu_loc` (default 0) and `prior_Mu_scale` (default 1), both vectors of
length K. **[Q2]**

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
- Columns with fewer than 2 observed values or zero observed SD: error.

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
  rows are both allowed.
- Missed beeps must be present as rows. If rows are dropped, the model
  treats the remaining rows as consecutive. When `beep` is given, warn if
  the beep number increases by more than 1 within a day, which suggests
  dropped rows. **[Q5]**
- `beep` itself must not contain `NA` (error).
- Error if a column has fewer than 2 observed values.
- Leading and trailing all-missing rows add parameters but no information.
  Proposal: drop them with a message. **[Q6]**

### Stan side (all four models)

Data block additions:

    int<lower=0> N_mis;                       // number of missing cells
    array[N_mis] int<lower=1, upper=T> mis_t; // time index
    array[N_mis] int<lower=1, upper=K> mis_k; // variable index
    array[N_mis] int<lower=0, upper=1> mis_free; // 1 = no transition into t
    vector[K] prior_Mu_loc;
    vector[K] prior_Mu_scale;

`Y` keeps its type; missing cells are filled with 0 in R. Parameters:
`vector[K] mu; vector[N_mis] Y_mis;`. A local block in the model assembles
the completed `Y` (loop over `N_mis`, O(N_mis) per evaluation). The
likelihood loop is unchanged apart from subtracting `mu`.

`mis_free` is computed in R (t = 1, or first beep of a day in the `_beep`
models) so the Stan code does not need the beep logic twice.

`prior_only = 1` skips the likelihood as now; `mu` and `Y_mis` are then
sampled from their priors, which is harmless. In prior-only mode R passes
`N_mis = 0`, since the data values are not used.

### log_lik

With imputed values, `log_lik[t]` is the complete-data log-likelihood given
the current draw of `Y_mis`, not the observed-data likelihood that LOO
needs. Since `lfo()`, `model_weights()` and `forecast()` are not exported,
the proposal is:

- keep computing `log_lik` (on the completed data) so nothing breaks,
- document that it is not the observed-data likelihood for fits with
  missing values,
- `stan_gvar(ahead > 0)` errors if `data` has missing values,
- `forecast.stan_gvar()` gets the new data fields (one line, as for
  `prior_only`) and errors for fits with missing data.

The correct observed-data `log_lik` (marginalizing the missing components of
`Y[t]` given `Y[t-1]`) is a follow-up, needed before `lfo()` and
`model_weights()` are exported. **[Q7]**

### Output

- `arguments$missing`: data frame with `time`, `variable` and the index
  into `Y_mis`.
- `arguments$data` keeps `NA` in missing cells (on the transformed scale),
  so it is clear what was observed.
- New exported helper `imputed_values(fit, scale = c("original", "transformed"))`
  returning one row per missing cell with posterior mean, SD and 2.5/97.5%
  quantiles; `"original"` back-transforms with `center` and `scale`.
  Draws stay available via `rstan::extract(fit$stan_fit, "Y_mis")`. **[Q8]**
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
6. `_beep` models: missing first beeps of days.

Methods compared: new model; old model (0.2.0 behavior, fixed centering) on
complete data, as reference for condition 1; listwise deletion. Listwise
deletion needs no extra code: drop rows with missing values and pass a
`beep` vector that starts a new "day" after every gap, so the `_beep`
models skip every transition that involves a missing value.

Measures for `Beta`, `Rho` and `mu`: bias, RMSE, 95% coverage, interval
width, with MCSEs; for imputed values: coverage of the true deleted values.
Also divergences, R-hat, ESS and run time. Replications: 100 per cell for
the K = 3 conditions if run time allows, fewer for K = 6, stated in the
output.

Expected results, which decide whether the change ships:

- condition 1: coverage of the new model at least as good as the old one,
  smaller bias in autoregressive effects at n_t = 50;
- conditions 2–6: coverage near 95%, bias no worse than listwise deletion,
  and in the MAR condition clearly better;
- no increase in divergences, run time below 2× of a complete-data fit at
  30% missingness.

## 7. Tests (testthat)

- index bookkeeping: `mis_t`, `mis_k`, `mis_free` for small hand-built
  inputs, including whole missing rows and missing first beeps;
- standardization with `NA` (`center`, `scale` from observed values);
- input errors: `NA` in `beep`, empty columns, constant columns,
  `ahead > 0` with missing data, warning for dropped rows;
- Stan-based (`skip_on_cran()`): a fit with missing values runs, returns
  `Y_mis` of the right length, imputed values recover deleted values
  roughly; a complete-data fit recovers `mu` for data with known means;
- `imputed_values()` back-transformation;
- old fit objects without `mu` still work in `simulate()`.

## 8. Implementation steps

1. Stan: add `mu`, missing-value assembly and priors to all four models;
   regenerate `stanExports` once (separate commit, as before).
2. R: input checks, transformation with `NA`, index computation, new data
   fields in `stan_gvar()` and `forecast.stan_gvar()`.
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

- **[Q1]** Prior for missing values without an incoming transition:
  `normal(mu, 1)` on the standardized scale, or the stationary distribution?
- **[Q2]** Prior on `mu`: `normal(0, 1)` on the shifted and scaled data, user
  settable via `gvar_priors()`? Should `priors_from_fit()` also cover `mu`?
- **[Q3]** Add model-based standardized coefficients now or later?
- **[Q4]** Estimated mean as the only behavior, or keep fixed centering as an
  option for reproducing 0.2.0 results?
- **[Q5]** Warn about beep jumps within a day (suspected dropped rows), or
  leave this to the user?
- **[Q6]** Drop leading and trailing all-missing rows with a message?
- **[Q7]** Is keeping the complete-data `log_lik` with documentation
  acceptable for 0.3.0, given that its consumers are unexported?
- **[Q8]** Name and return format of `imputed_values()`; original scale as
  default?
