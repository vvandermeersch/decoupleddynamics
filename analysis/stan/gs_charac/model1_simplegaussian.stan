// Gaussian curve fitted to daily GPP
// Allows to compute analytically the growing season characteristics

functions {
  
  vector simple_gaussian(vector x, real gpp0, real gamma, real peakday, real width) {
    return gpp0 + gamma * exp(-0.5 * square((x - peakday) / width));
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
  vector[N_stands] gpp0; // winter GPP, baseline
  vector<lower=0>[N_stands] sigma; // observation error

  vector[N_stands] mu_peakday; // mean DOY of peak
  vector[N_stands] mu_log_gamma; // mean log amplitude
  vector[N_stands] mu_log_width; // mean log width, log(days) 

  // year-to-year variation within stands (shared across stands)
  real<lower=0> tau_peakday;
  real<lower=0> tau_log_gamma;
  real<lower=0> tau_log_width;

  // stand-year level
  vector[N_years] peakday;
  vector[N_years] log_gamma;
  vector[N_years] log_width;

}

transformed parameters {

  vector[N_years] gamma = exp(log_gamma); 
  vector[N_years] width = exp(log_width);

  // growing-season metrics
  vector[N_years] SOS; // day where the curve > gpp_thresh (doy)
  vector[N_years] EOS; // day where the curve < gpp_thresh again (doy)
  vector[N_years] GSL; // EOS-SOS (days)
  vector[N_years] GPP_max; // gpp0 + gamma
  vector[N_years] AUC; // integral of the curve between SOS and EOS

  vector[N] f; // fitted curve

  for (s in 1:N_stands) {
    for (sy in stand_start_idxs[s]:stand_end_idxs[s]) {
      int start = 1 + N_days * (sy - 1);
      int end = N_days * sy;

      f[start:end] = simple_gaussian(days_vec, gpp0[s], gamma[sy], peakday[sy], width[sy]);

      // gpp0 + gamma * exp(-0.5 * z^2) = gpp_thresh
      real r = (gpp_thresh - gpp0[s]) / gamma[sy];
      real h; // half GSL
      if (r >= 1){
        h = 0; // always < threshold
      }else if (r <= 0){
        h = N_days; // always > threshold
      }else{
        h = width[sy] * sqrt(-2 * log(r));
      }
        
      SOS[sy] = fmax(peakday[sy] - h, 1);
      EOS[sy] = fmin(peakday[sy] + h, N_days);
      GSL[sy] = EOS[sy] - SOS[sy];
      GPP_max[sy] = gpp0[s] + gamma[sy];
      AUC[sy] = gpp0[s] * GSL[sy] + gamma[sy] * width[sy] * sqrt(2 * pi()) * (normal_cdf(EOS[sy] | peakday[sy], width[sy]) - normal_cdf(SOS[sy] | peakday[sy], width[sy]));
    }
  }

}

model {

  gpp0 ~ normal(0, 1);
  sigma ~ normal(0, 1);

  mu_peakday ~ normal(180, 80/2.57);
  mu_log_gamma ~ normal(log(5), 0.75);
  mu_log_width ~ normal(log(40), log(2)/2.57);

  tau_peakday ~ normal(0, 10);
  tau_log_gamma ~ normal(0, 0.25);
  tau_log_width ~ normal(0, 0.25);

  for (s in 1:N_stands) {
    for (sy in stand_start_idxs[s]:stand_end_idxs[s]) {

      peakday[sy] ~ normal(mu_peakday[s], tau_peakday);
      log_gamma[sy] ~ normal(mu_log_gamma[s], tau_log_gamma);
      log_width[sy] ~ normal(mu_log_width[s], tau_log_width);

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


