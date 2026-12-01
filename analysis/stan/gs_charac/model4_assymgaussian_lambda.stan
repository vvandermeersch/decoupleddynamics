// one width before the peak ("spring") and one after ("autumn")
// and the autumn shape is a generalized gaussian (idea from Mike, in my black notebook)
// this allows som flexibility, closer to a plateau after peak day

functions {
  
  vector asym_gaussian(vector x, real gpp0, real gamma, real peakday,
                       real width_s, real width_a, real lambda_a) {
    int n = rows(x);
    vector[n] out;
    for (i in 1:n) {
      if (x[i] < peakday)
        out[i] = gpp0 + gamma * exp(-0.5 * square((peakday - x[i]) / width_s));
      else
        out[i] = gpp0 + gamma * exp(-0.5 * pow((x[i] - peakday) / width_a, lambda_a));
    }
    return out;
  }

  // modified from: https://docs.scipy.org/doc/scipy/tutorial/stats/continuous_gennorm.html
  // the way I wrote it, only valid after the peak day
  real gen_norm_cdf(real x, real mu, real width, real beta) {
    return 0.5 + 0.5 * gamma_p(1 / beta, 0.5 * pow((x - mu) / width, beta));
  }
  
}

data {

  int<lower=1> N;
  int<lower=1> N_stands;
  array[N_stands] int<lower=1> N_years_perstand;
  int<lower=1> N_years;
  int<lower=1> N_days;
  array[N_stands] int<lower=1> stand_start_idxs;
  array[N_stands] int<lower=1> stand_end_idxs;
  vector[N] gpp_obs;

  real gpp_thresh;  // GPP threshold defining SOS and EOS

}

transformed data {

  vector[N_days] days_vec = linspaced_vector(N_days, 1, N_days);

}

parameters {

  // stand level
  vector<upper=gpp_thresh>[N_stands] gpp0; // winter GPP, baseline (below the threshold)
  vector<lower=0>[N_stands] sigma; // observation error

  vector[N_stands] mu_SOS; // mean start of season (DOY)
  vector[N_stands] mu_peakday; // mean DOY of peak
  vector[N_stands] mu_EOS; // mean end of season (DOY)
  vector[N_stands] mu_log_gamma; // mean log of the peak height above the threshold
  vector[N_stands] mu_log_lambda_a; // mean log(lambda_a - 1), autumn shape

  // year-to-year variation within stands (shared across stands)
  real<lower=0> tau_SOS;
  real<lower=0> tau_peakday;
  real<lower=0> tau_EOS;
  real<lower=0> tau_log_gamma;
  real<lower=0> tau_log_lambda_a;

  // stand-year level
  vector<lower=1, upper=N_days>[N_years] SOS;
  vector<lower=1, upper=N_days>[N_years] peakday;
  vector<lower=1, upper=N_days>[N_years] EOS;
  vector[N_years] log_gamma; 
  vector[N_years] log_lambda_a; 

}

transformed parameters {

  vector[N_years] gamma; // amplitude, gpp0 + gamma > gpp_thresh by construction
  vector[N_years] width_s; // spring width (days), derived from SOS
  vector[N_years] width_a; // autumn width (days), derived from EOS
  vector[N_years] lambda_a = 1 + exp(log_lambda_a); // autumn shape

  // growing-season metrics
  vector[N_years] GSL = EOS - SOS; // (days)
  vector[N_years] GPP_max; // gpp0 + gamma
  vector[N_years] AUC; // integral of the curve between SOS and EOS

  vector[N] f; // fitted curve

  for (s in 1:N_stands) {
    
    for (sy in stand_start_idxs[s]:stand_end_idxs[s]) {
      int start = 1 + N_days * (sy - 1);
      int end = N_days * sy;

      gamma[sy] = (gpp_thresh - gpp0[s]) + exp(log_gamma[sy]);

      // gpp0 + gamma * exp(-0.5 z^2) = gpp_thresh at SOS and EOS
      real q = -2 * log((gpp_thresh - gpp0[s]) / gamma[sy]);
      real z_s = sqrt(q); // spring: Gaussian
      real z_a = pow(q, 1 / lambda_a[sy]); // autumn: generalized Gaussian
      width_s[sy] = (peakday[sy] - SOS[sy]) / z_s;
      width_a[sy] = (EOS[sy] - peakday[sy]) / z_a;

      f[start:end] = asym_gaussian(days_vec, gpp0[s], gamma[sy], peakday[sy], width_s[sy], width_a[sy], lambda_a[sy]);

      GPP_max[sy] = gpp0[s] + gamma[sy];
      
      // spring half (SOS to peak) + autumn half (peak to EOS)
      real AUC_spring = gpp0[s] * (peakday[sy] - SOS[sy]) + gamma[sy] * width_s[sy] * sqrt(2 * pi()) * (0.5 - normal_cdf(SOS[sy] | peakday[sy], width_s[sy]));
      real AUC_fall = gpp0[s] * (EOS[sy] - peakday[sy]) + gamma[sy] * width_a[sy] * pow(2, 1 + 1 / lambda_a[sy]) * tgamma(1 + 1 / lambda_a[sy]) * (gen_norm_cdf(EOS[sy] | peakday[sy], width_a[sy], lambda_a[sy]) - 0.5);

      AUC[sy] = AUC_spring + AUC_fall;
);
    }
  }

}

model {

  gpp0 ~ normal(0, 1);
  sigma ~ normal(0, 1);

  mu_SOS ~ normal(110, 20);
  mu_peakday ~ normal(180, 20);
  mu_EOS ~ normal(310, 20);
  mu_log_gamma ~ normal(log(4), 0.75);
  mu_log_lambda_a ~ normal(0, 1);

  tau_SOS ~ normal(0, 10);
  tau_peakday ~ normal(0, 10);
  tau_EOS ~ normal(0, 10);
  tau_log_gamma ~ normal(0, 0.25);
  tau_log_lambda_a ~ normal(0, 0.25);

  for (s in 1:N_stands) {
    for (sy in stand_start_idxs[s]:stand_end_idxs[s]) {

      SOS[sy] ~ normal(mu_SOS[s], tau_SOS);
      peakday[sy] ~ normal(mu_peakday[s], tau_peakday);
      EOS[sy] ~ normal(mu_EOS[s], tau_EOS);
      log_gamma[sy] ~ normal(mu_log_gamma[s], tau_log_gamma);
      log_lambda_a[sy] ~ normal(mu_log_lambda_a[s], tau_log_lambda_a);

      int start = 1 + N_days * (sy - 1);
      int end = N_days * sy;

      gpp_obs[start:end] ~ normal(f[start:end], sigma[s]);
    }
  }

}

generated quantities {

  array[N] real gpp_pred;

  for (s in 1:N_stands) {
    for (sy in stand_start_idxs[s]:stand_end_idxs[s]) {
      int start = 1 + N_days * (sy - 1);
      int end = N_days * sy;

      gpp_pred[start:end] = normal_rng(f[start:end], sigma[s]);
    }
  }

}
