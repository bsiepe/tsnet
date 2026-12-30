# tsnet (development version)

* The default of `prior_Rho_scale` for `cov_prior = "LKJ"` changed from
  `sqrt(0.5)` to `2`. `prior_Rho_scale` is the precision of a beta prior on
  the rescaled partial correlations. The new default is the uniform prior
  that the documentation described, whereas the previous default was
  U-shaped and favored partial correlations close to -1 and 1. Results of
  models with `cov_prior = "LKJ"` and default priors therefore change; pass
  `priors = list(prior_Rho_scale = matrix(sqrt(0.5), K, K))` to reproduce
  results of version 0.2.0. Models with `cov_prior = "IW"` are not affected.
* The documentation of the priors in `stan_gvar()` was corrected: the
  default of `cov_prior` is `"IW"`, the inverse Wishart prior is placed on
  the precision matrix, and `prior_Rho_marginal` is the prior variance (not
  the standard deviation) of the partial correlations.
* New `simulate_gvar()` simulates data from a GVAR model with known temporal
  coefficients and innovation covariance matrix.
* New `gvar_stationary()` computes the stationary covariance matrix and the
  standardized parameters implied by a GVAR model, which are the appropriate
  reference when checking parameter recovery of a model fitted to
  standardized data.
* `stan_gvar()` gains the argument `prior_only` to sample from the prior
  distribution without conditioning on the data. `print()` indicates
  prior-only fits and `compare_gvar()` does not accept them. The values of
  the data are not used for prior-only fits, so placeholder data can be
  passed.
  Prior-only fits with `cov_prior = "LKJ"` give a warning if the beta prior
  on a partial correlation is unbounded.
* New `simulate()` method for `tsnet_fit` objects for posterior predictive
  simulation, or prior predictive simulation for prior-only fits. By
  default, non-stationary draws are not used, and a message reports how
  many were dropped.
* New `gvar_priors()` returns the default priors of `stan_gvar()` with
  optional overrides and checks names and dimensions.
* New `priors_from_fit()` turns the posterior of the temporal coefficients of
  a fitted model into priors for a new model.
* New `prior_posterior_summary()` reports prior and posterior means and
  standard deviations as well as the posterior contraction for each edge.
* `stan_gvar()` now warns if `priors` contains unknown names, which were
  silently ignored before.
* `stan_gvar()` now stores the sample means and standard deviations used to
  standardize the data in `arguments$center` and `arguments$scale`.
* `stan_gvar(cov_prior = "LKJ", rmv_overnight = TRUE)` returned an empty fit
  without draws unless `ahead > 0`, because the data passed to Stan had
  the wrong dimensions.
* `stan_gvar(rmv_overnight = TRUE)` skipped the transitions into the
  smallest beep number, so the overnight transition into a day that starts
  above it (for example because the first beep of the day was missing and
  its row dropped) was kept. Days now start wherever the beep number does
  not increase. Results only change for such data.
* `stan_gvar()` gains the argument `day`. Together with `beep`, it defines
  day boundaries unambiguously; alone, it describes designs with one
  observation per day.
* `stan_gvar()` now checks `beep` and `day`, and warns if they suggest that
  rows of missed beeps or days were dropped, because the rows around such a
  gap are treated as consecutive.
* `stan_gvar()` now estimates the process means `mu`:
  `Y[t] = mu + Beta (Y[t-1] - mu) + zeta[t]`. Up to version 0.2.0, the
  observed means were treated as the process means, so their uncertainty
  was ignored. Results of all models therefore change slightly. The data
  are still shifted by the observed means (and scaled unless
  `center_only = TRUE`) before fitting, so `mu` is close to 0.
* New priors `prior_Mu_loc` (default 0) and `prior_Mu_scale` (default 1) for
  the process means, given in observed standard deviations of each
  variable around its observed mean, also with `center_only = TRUE`.
* `stan_gvar()` now checks the `priors` like `gvar_priors()` does, and stops
  with an error for constant variables.
* With `center_only = TRUE`, all priors now refer to standardized variables
  and are converted to the units of the data with the observed standard
  deviations, similar to the autoscaling in `rstanarm`. Before, the priors on
  `Beta` and `prior_S` (and, with `cov_prior = "LKJ"`, on the log innovation
  SDs) were used in raw units, which could strongly shrink
  effects between variables with different variances and, with
  `cov_prior = "IW"`, the innovation variances of variables with a variance
  far above 1. Results of such fits change, and custom priors passed with
  `center_only = TRUE` are now interpreted as standardized.
  `priors_from_fit()` and `prior_posterior_summary()` convert accordingly.
* `stan_gvar()` gains the argument `autoscale`. With `autoscale = FALSE` and
  `center_only = TRUE`, all priors are given in the units of the data and
  used as given, so that they do not depend on the observed standard
  deviations (#10).
* `simulate()` for `tsnet_fit` objects simulates around the drawn process
  means.
* `stan_gvar()` now supports missing values, coded as `NA`. They are
  estimated together with the other parameters, also for completely missed
  beeps. The model starts at the first complete row (of each day with
  `rmv_overnight = TRUE`). `arguments$missing` lists the missing values.
  Before, data with missing values resulted in a fit without draws. Forecasts
  with `ahead` are not available for data with missing values.
* The new function `imputed_values()` returns the posterior mean, standard
  deviation, and 95% interval of each imputed value on the original scale.
  `print()` for `tsnet_fit` objects reports the number of missing values.
* `stan_gvar()` now stops with an error if the data contain infinite values, or
  if a variable has fewer than two different observed values in the rows that
  the model predicts.
* `stan_gvar()` now stops with an error if `center_only` is not `TRUE` or
  `FALSE`. Before, other values were treated as `FALSE`.

# tsnet 0.2.0
* Fixed documentation issues (e.g., wrong display of LaTex equations).
* Fixed test for ggplot object.
* Added experimental forecasting functionality.

# tsnet 0.1.0

* Initial CRAN submission.
