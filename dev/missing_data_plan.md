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

### Changes after review 2

- One transition mask `has_prev`, computed in R, replaces the
  `beep[t] > min(beep)` rule inside the `_beep` models and defines which
  missing values get the initial-value prior (4.).
- Validation: fixed replication counts, a pilot run, a smaller design,
  numerical ship criteria with MCSEs, an MAR generator that depends only on
  observed values, and each fit's own shift and scale (6.).
- `mu` is described as the process mean only for stationary draws (2.).
- Cost of `complete_data()` corrected to O(TK) (4.).
- Notes on how mlts handles gaps (10.).
- New optional `day` argument, also usable alone for daily diaries (4.).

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

`mu` is the fixed point of the process. Only for stationary draws of `Beta`
(spectral radius below 1) is it the long-run process mean; the models do not
constrain `Beta` to be stationary. The docs say so, in line with the
existing stationarity notes of `simulate()` and `check_eigen()`.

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
- New optional argument `day = NULL` (after `beep`), see "Day argument"
  below. Without `day`, day boundaries come from beep resets.
- Day boundaries are defined once, in R: a new day starts at row t > 1 if
  `day[t] > day[t-1]`, or, without `day`, if `beep[t] <= beep[t-1]`.
  From this, R computes the transition mask
  `has_prev[t]` (0 for t = 1 and, with `rmv_overnight = TRUE`, for the first
  row of each day; 1 otherwise). The mask is the only source of truth: the
  `_beep` models use it in the likelihood and in `log_lik`, and missing
  values at rows with `has_prev = 0` get the initial-value prior. The
  standard models skip only t = 1, as now.
- Two warnings when `beep` is given without `day` (with `day`, missed
  occasions are inserted instead, see "Day argument"; the warnings apply
  also with `rmv_overnight = FALSE`,
  where the standard models would treat the rows around a gap as
  consecutive): **[Q5]**
  - within a day, the beep number increases by more than 1;
  - a day after the first starts above `min(beep)`.

  Both suggest dropped rows, and the message asks to insert missed beeps as
  `NA` rows. False positives are possible if a design numbers beeps by
  schedule slots that are skipped on purpose; the warning text says so. The
  first day may start at any beep (a study that starts at noon).
- For every input that passes both checks, the new mask equals the current
  `beep[t] > min(beep)` rule, so results do not change. For inputs that
  trigger the second warning they do change: the current rule includes the
  overnight transition into a day that starts above `min(beep)`. This
  happens today when users drop rows with missing values before fitting
  (necessary until now) and the first beep of a day was missing. This is a
  bug fix for NEWS.
- Without `day`, some gaps stay ambiguous: if day 1 ends at beep 6 and day 2
  starts at beep 8 (both partly dropped), the rows look like one day with a
  gap. The first warning catches this, but the transition is kept. `day`
  resolves it.

### Day argument

`day`: optional vector of length `nrow(data)` with integer day numbers (for
example 1, 2, 3, ...; any integer-valued numbers work, gaps included). It
must be non-decreasing without `NA`, otherwise error. Three ways to describe
the design:

| given | design | day boundaries | gap check |
|---|---|---|---|
| `beep` only | several beeps per day | beep resets (as now) | heuristic, see above |
| `beep` and `day` | several beeps per day | `day` changes | exact |
| `day` only | one observation per day (daily diary) | every row is a day | exact |

- `beep` and `day`: within a day, `beep` must strictly increase (error
  otherwise). Missed beeps are detected exactly: a beep jump of more than 1
  within a day, or a day (not the first) starting above `min(beep)`.
  Missing whole days do not matter with `rmv_overnight = TRUE`, since no
  transition crosses a night. With `rmv_overnight = FALSE` the standard
  model treats the last beep of one day and the first beep of the next
  observed day as consecutive, as now; this is documented.
- `day` only: `day` must strictly increase (two rows on the same day need
  `beep`; error). Each transition goes from one day to the next, so
  `rmv_overnight = TRUE` is an error here ("every transition is
  overnight"); the standard models are used. A day jump of more than 1 means
  missed days.
- Detected missed occasions are inserted automatically as `NA` rows, with a
  message, whenever the grid is exact **[Q10]** (`day` only: missing days; `beep` and `day`: missing beeps
  within a day and missing first beeps of a day, up to `min(beep)`).
  Trailing missed beeps of a day are not inserted, because the day's
  maximum beep number is unknown and, with `rmv_overnight = TRUE`, they
  carry no information. Inserted rows are marked, and `arguments$data` and
  `imputed_values()` contain them.
- `day` is stored in `arguments`, and `lfo.stan_gvar()` and
  `forecast.stan_gvar()`, which rebuild the call or the Stan data, pass it
  on. `imputed_values()` adds `day` and `beep` columns when they were
  given.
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

The `_beep` models additionally get
`array[T] int<lower=0, upper=1> has_prev;` (see Input) and use it instead of
`beep[t] > first_beep`. `beep` stays in their data for the `ahead` forecast.

`Y` keeps its type; missing cells are filled with 0 in R. Parameters:
`vector[K] mu; vector[N_mis] Y_mis;`. A user-defined Stan function
`complete_data(Y, Y_mis, mis_t, mis_k)` returns the completed `Y`. It copies
`Y` and replaces N_mis cells, so it costs O(TK + N_mis) per call, small
next to the O(TK²) likelihood; the runtime benchmark covers this. It is
called in the model block and again in generated quantities, because a
local variable of the model block is not visible there. Storing the
completed data as a transformed parameter would also work, but would save
T × K values per draw. The likelihood loop is unchanged apart from
subtracting `mu`; the local variable `mu` that the models now use for the
conditional mean is renamed.

`mis_free` is `1 - has_prev[mis_t]`, so the prior and the likelihood cannot
disagree.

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
`dev/output/`. Data from `simulate_gvar()` with a fixed truth and nonzero
generating means.

Design (the full factorial of the first draft would need roughly 17,000
fits at 100 replications):

- core: K = 3, moderate autoregression, n_t = 50, 100, 200, all seven
  conditions below, 200 replications per cell;
- extension: K = 6 at n_t = 100, and strong autoregression (K = 3,
  n_t = 100), each for conditions 1, 2b and 4 only, 100 replications.

A pilot with 5 replications per cell measures run time first. If the full
run does not fit into about one night, replications are reduced for the
extension only, and the reduced numbers are stated before the main run
starts, not afterwards.

Missingness conditions:

1. none (checks the mean change alone),
2. MCAR cells: (a) 10%, (b) 30%,
3. MCAR whole beeps, 20%,
4. MAR: variable 1 is always observed; at each beep the other variables
   are missing together with probability `plogis(a + b * Y[t, 1])`, with
   a and b chosen for about 25% missing beeps and a clear dependence. The
   mechanism uses only values that are always observed, so it is MAR by
   construction; deleting incomplete transitions is then biased,
5. blocks: runs of 3–5 consecutive missing beeps, 20% of beeps in total,
6. `_beep` models with days of 10 beeps (n_t / 10 days), given as `beep`
   and `day`: missing first beeps of days (30% of days) and a missing first
   row. Sensitivity check for Q1:
   refit with prior SD 2 instead of 1 for missing values without an
   incoming transition.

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

Failures. A fit fails if it errors, or if any R-hat > 1.05 or bulk ESS
< 100 for `Beta`, `Rho` or `mu`. Failure rates are reported per method and
cell. Measures for one method use its successful replications. Comparisons
between methods are paired and use the replications in which both
succeeded. A cell is evaluable for a method if at least 90% of its
replications succeed; ship criteria apply to evaluable cells only, and a
non-evaluable cell of the new model counts as a failed criterion.

Truth. The fitted scale differs per fit, because each fit is shifted by its
own observed mean c and divided by its own observed SDs D (D = I with
`center_only`). The deletion comparator uses fewer rows, so its c and D
differ from those of the new model on the same replicate; the script always
reads them from the fit (`arguments$center`, `arguments$scale`). Exactly,
the fitted parameters are D⁻¹ Beta D, D⁻¹ Sigma D⁻¹ and D⁻¹ (mu − c). The
script back-transforms the posterior draws of each fit to the generating
scale (Beta = D Beta* D⁻¹, mu = c + D mu*) and compares them with the fixed
generating values. This keeps one estimand per condition; coverage is the
same as when transforming the truth instead, since each element is
multiplied by a constant per replicate. The diagonal of `Beta` and `Rho` are
unaffected by the scaling. The truth from `gvar_stationary()` (population
SDs) is only approximately right here and is not used.

Measures for `Beta`, `Rho` and `mu`: bias, RMSE, 95% coverage, interval
width, with MCSEs; for imputed values: coverage of the true deleted values.
Also divergences, R-hat, ESS and run time. With 200 replications, the MCSE
of a 95% coverage rate is 1.5 percentage points (2.2 with 100).

Ship criteria, fixed before the main run. Coverage is averaged over the
elements of a parameter type (`Beta`, `Rho`, `mu`); "MCSE" is the MCSE of
the quantity in question.

1. Coverage of the new model: averaged coverage in [0.92, 0.98] for every
   parameter type in every evaluable cell, and no single element below
   0.88.
2. Condition 1: averaged coverage of the new model for `Beta` not lower than
   the old model's by more than 2 MCSE of the paired difference.
3. Conditions 2–6: mean absolute bias of `Beta` not larger than that of
   deleting incomplete transitions by more than 2 MCSE of the paired
   difference.
4. Condition 6: across replications, the median absolute change of the
   posterior means between prior SD 1 and 2 is below 0.1 posterior SD for
   `Beta` and `Rho`.
5. Share of fits with any divergent transition at most 2 percentage points
   above the complete-data fits of the new model in the same cell; median
   run time at 30% missing cells at most 2× that of complete-data fits.

Expected, but not a ship criterion: smaller bias in the autoregressive
effects than the old model at n_t = 50, and smaller bias than deletion in
the MAR condition. These are reported with MCSEs.

If a criterion fails, the result and the likely cause go into the report,
and we decide whether to fix and rerun the affected cells or release
without the change (8.); thresholds are not changed after seeing the
results.

## 7. Tests (testthat)

- index bookkeeping: `mis_t`, `mis_k`, `mis_free`, `has_prev` for small
  hand-built inputs, including whole missing rows at the start and end,
  missing first beeps, and a day starting above `min(beep)`;
- `has_prev` equals the old `beep[t] > min(beep)` rule for inputs without
  warnings;
- `day`: the three designs of the table in 4., invalid `day` (decreasing,
  `NA`, duplicates without `beep`, beeps not increasing within a day),
  `rmv_overnight = TRUE` with `day` only, detection (and, depending on
  Q10, insertion) of missed beeps and days;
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

## 8. Implementation: pull requests and review

### Principles

- Each PR does one thing and can be reviewed on its own. `main` stays
  releasable after every merge, so the fallback on 12 December is "release
  what is merged".
- At most about 500 changed lines per PR, not counting generated Stan code.
  For comparison, PR #3 changed 5,165 lines: 1,074 in generated
  `stanExports_*.h`, 1,285 in dev scripts, output and notes, about 600 in
  tests and 800 in R code.
- Generated `src/stanExports_*` files are marked `linguist-generated` in
  `.gitattributes`, so GitHub collapses them in the diff. They are still
  regenerated in a separate commit.
- Validation scripts and their output get their own PRs, separate from
  package code.
- Commits stay small and each can be reviewed alone; the PR description
  lists them in order.
- A PR that changes results is merged only after its validation passes the
  ship criteria (6.). Meanwhile, the next PR may be built on top of it, but
  at most two PRs are open at a time.

### Sequence

| PR | Content | Stan | Size (approx.) |
|---|---|---|---|
| 1 | This plan, `.gitattributes` | – | plan only |
| 2 | Time structure: `beep` checks, `day` argument, `has_prev` mask, gap warnings; `_beep` models use the mask (bug fix, NEWS) | small | 300 |
| 3 | Estimated mean: `mu` in all four models, `prior_Mu_loc`/`prior_Mu_scale` in `gvar_priors()`, shift and scale with `na.rm`, `simulate()` with `mu`, NEWS | yes | 400 |
| 4 | Validation of the mean (condition 1, criteria 1–2): script and short report | – | dev only |
| 5 | Missing data core: `Y_mis`, `complete_data()`, input checks, prior-only path, errors for `ahead`, `lfo()`, `forecast()`, `arguments$missing`, `print()` | yes | 500 |
| 6 | `imputed_values()` and automatic insertion of missed occasions with `day` | – | 300 |
| 7 | Validation of missing data (conditions 2–6): pilot, main run, report | – | dev only |
| 8 | Release preparation for 0.3.0: version, NEWS, CRAN checks | – | small |

PR 3 is merged after PR 4 passes, PR 5 after PR 7 passes. PR 2 and PR 6 do
not change results for complete data without gaps and only need tests.
If PR 7 fails, PRs 5 and 6 stay open and 0.3.0 ships with PRs 2–4.

### Review loop for each PR

1. Implement in small commits on a branch from `main` (or from the open PR
   it builds on). Run the tests of the changed files, then the full test
   suite; for PRs with Stan or roxygen changes also `R CMD check` in the
   background. The PR description says exactly what ran and with which
   result.
2. Claude review before pushing: `/code-review` at high effort on the
   branch diff, in fresh subagents that have not seen the implementation.
   Confirmed findings are fixed in separate commits.
3. Push and open a draft PR. Request a review by GitHub Copilot, a
   different model that sees only the diff:
   `gh pr edit <n> --add-reviewer "@copilot"`.
4. Triage the Copilot comments: fix, or reply with the reason for not
   fixing.
5. Maintainer review. The PR description has a "How to review" section:
   the files in reading order, the few points that need a human decision,
   and what can be skimmed. For PRs 3 and 5 (the statistical core), an
   additional review by the maintainer's own AI in VS Code, as for this
   plan.
6. The maintainer marks the PR ready and merges.

### Schedule

| Dates | Work |
|---|---|
| 30 Nov – 1 Dec | PRs 1 and 2 |
| 2 – 4 Dec | PR 3, validation PR 4 overnight |
| 4 – 7 Dec | PR 5 |
| 7 – 11 Dec | PR 6, validation PR 7 (pilot, then overnight main run) |
| 12 Dec | decision on shipping missing data |
| 13 – 18 Dec | PR 8, win-builder, CRAN submission |

The bottleneck is review time: about six maintainer reviews in two weeks.
If the missing-data validation is not convincing by 12 December, 0.3.0
ships without PRs 5 and 6, or the submission moves to early January.

## 9. Out of scope

- Observed-data `log_lik`, LOO, `lfo()`, `model_weights()`, forecasting with
  missing data (7.).
- Missing not at random.
- Model-based standardized coefficients (3.).
- Unequal time intervals beyond the existing overnight handling, including
  a helper that inserts `NA` rows for nights or for a continuous time
  variable (10.).
- Multilevel models.

## 10. Reference implementations

Checked against `mlts` (installed version 2.0.1.9000, GPL ≥ 3; tsnet is
GPL-3, so code reuse would be possible, but none is planned).
`prepare_data()` and `create_missings()` work as follows:

- Gaps are never handled by skipping transitions. Missed occasions are
  inserted as `NA` rows on a regular time grid and then imputed in the
  model. With `beep` and `days`, the grid index is
  `(day - 1) * n_overnight_NAs + beep`, so each night becomes a fixed
  number of `NA` rows, as in DSEM (Asparouhov, Hamaker & Muthén, 2018).
  With a continuous `time` and `tinterval`, observations are rounded to the
  grid and shifted if two fall into one interval.
- Days come from an explicit `days` column; they are not inferred from
  beep resets.
- Leading and trailing rows with any missing value are dropped (each
  person's series starts and ends with a complete row), and `max_NA_seq`
  optionally drops long runs of missing rows.
- `na.rm = TRUE` deletes incomplete rows without accounting for gaps.

What this means for tsnet:

- The explicit `days` column is the reason for **[Q9]**.
- The night-as-missing-rows approach becomes possible for tsnet users once
  missing data are supported: insert `NA` rows between days and use the
  standard model. It models the night as several unobserved steps of the
  same process, which is a different assumption from removing the
  overnight transition. A helper for this is out of scope (9.), but the
  vignette or docs can mention it.
- mlts drops incomplete endpoint rows, whereas this plan keeps them
  (review 1). For tsnet, keeping them is consistent with how missing values
  at other rows without an incoming transition are treated, and it keeps
  row indices stable. Both are defensible; the difference in results
  should be negligible except for very short series.

## Questions for reviewers

Status: all questions are settled (Q2, Q5, Q7, Q9 and Q10 decided by the
maintainer after review 2); Q1 gets a sensitivity check.

- **[Q1]** Prior for missing values without an incoming transition:
  `normal(mu, 1)` on the standardized scale, or the stationary distribution?
  Review 1: keep `normal(mu, 1)`, check sensitivity (6.).
- **[Q2]** Settled: prior on `mu` `normal(0, 1)` in observed SDs relative to
  the observed mean, also with `center_only = TRUE`, user settable via
  `gvar_priors()`. `priors_from_fit()` stays limited to `Beta`.
- **[Q3]** Model-based standardized coefficients: later.
- **[Q4]** Estimated mean as the only behavior; 0.2.0 stays installable for
  reproducing old results; NEWS states the changed estimand.
- **[Q5]** Settled: warn about suspected dropped rows whenever `beep` is
  given without `day`, also with `rmv_overnight = FALSE`. With `day`, the
  missed occasions are inserted instead (Q10).
- **[Q6]** All-missing rows at the start and end are kept.
- **[Q7]** Settled: complete-data `log_lik` kept and documented, with
  `lfo()`, `model_weights()` and `forecast()` erroring for missing-data
  fits; observed-data `log_lik` is a follow-up.
- **[Q8]** `imputed_values()`, original scale by default, input row indices,
  zero rows for complete data, error for prior-only and old fits.
- **[Q9]** Settled: optional `day` argument, usable with `beep` or alone for
  daily diaries (4., "Day argument").
- **[Q10]** Settled: if `day` makes missed occasions unambiguous, they are
  inserted as `NA` rows automatically, with a message.
