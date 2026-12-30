////////////////////////////////////////////////////////////////////////////////
// VAR-Model with Custom Priors
////////////////////////////////////////////////////////////////////////////////
functions {
#include /include/complete_data.stan
}
////////////////////////////////////////////////////////////////////////////////
data {
  int<lower=0> K; // number of predictors
  int<lower=0> T; // number of time points
  array[T] int beep; // beep number
  array[T] int<lower=0, upper=1> has_prev; // 0: transition into t not modeled
  // Responses. Missing cells use 0 as a placeholder (see mis_t/mis_k)
  array[T] vector[K] Y;
  // Missing values
  int<lower=0> N_mis; // number of imputed cells (none in unused rows)
  array[N_mis] int<lower=1, upper=T> mis_t; // their time points
  array[N_mis] int<lower=1, upper=K> mis_k; // their variables
  // Priors
  matrix[K,K] prior_Beta_loc; // locations for priors on Beta matrix
  matrix[K,K] prior_Beta_scale; // scales for priors on Beta matrix
  vector[K] prior_Mu_loc; // locations for priors on the process means
  vector<lower=0>[K] prior_Mu_scale; // scales for priors on the process means
  matrix[K,K] prior_S; // prior for scale matrix
  real<lower=1> prior_delta; // prior for partial corr: marginal beta parameter
  int<lower=0, upper=1> prior_only; // skip the likelihood?
}
////////////////////////////////////////////////////////////////////////////////
transformed data{
  int first_beep = min(beep);
}
////////////////////////////////////////////////////////////////////////////////
parameters {
  // Temporal
  matrix[K,K] Beta_raw; //
  //real mu_Beta;
  //real<lower=0> sigma_Beta;

  // Process means
  vector[K] mu;

  // Missing values
  vector[N_mis] Y_mis;

  // Contemporaneous
  cov_matrix[K] Theta;
}
////////////////////////////////////////////////////////////////////////////////
transformed parameters{
  // Non-centered parameterization for Beta matrix
  matrix[K,K] Beta = Beta_raw .* prior_Beta_scale + prior_Beta_loc;
  //matrix[K,K] Beta = Beta_raw * sigma_Beta + mu_Beta;

  matrix[K,K] Sigma = inverse_spd(Theta);

  // Partial correlation matrix
  matrix[K,K] Rho;
  {
    for(i in 1:K){
      for(j in 1:K){
        if(i != j){
          Rho[i,j] = -Theta[i,j] / sqrt(Theta[i,i] * Theta[j,j]);
        }else{
          Rho[i,j] = 0;
        } // end else
      } // end j
    } // end i
  }
}
////////////////////////////////////////////////////////////////////////////////
model {
  // Priors
  target+=   std_normal_lpdf(to_vector(Beta_raw));    // prior on Beta
  target += normal_lpdf(mu | prior_Mu_loc, prior_Mu_scale); // prior on mu
  //target+= student_t_lpdf(mu_Beta | 3,0,2);
  //target+= student_t_lpdf(sigma_Beta | 3,0,2);
  target+=   inv_wishart_lpdf(Theta | prior_delta + K - 1, prior_S);  // prior on precision matrix
  if(prior_only == 0){
    array[T] vector[K] Y_full = complete_data(Y, Y_mis, mis_t, mis_k);
    for(t in 2:T){
      if(has_prev[t] == 1){
        vector[K] cond_mean = mu + Beta * (Y_full[t-1] - mu);
        target += multi_normal_lpdf(Y_full[t,] | cond_mean, Sigma);
      }
    }
  }
}
////////////////////////////////////////////////////////////////////////////////
generated quantities{
  int min_beep = first_beep;
  // zero for transitions that are not modeled
  vector[T-1] log_lik = rep_vector(0, T - 1);
  {
    array[T] vector[K] Y_full = complete_data(Y, Y_mis, mis_t, mis_k);
    for(t in 2:T){
      if(has_prev[t] == 1){
        vector[K] cond_mean = mu + Beta * (Y_full[t-1] - mu);
        log_lik[t-1] = multi_normal_lpdf(Y_full[t, ] | cond_mean, Sigma);
      }
    }
  }
}
