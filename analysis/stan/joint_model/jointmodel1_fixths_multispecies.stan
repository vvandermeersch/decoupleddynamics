// Joint model!
// Characterize the growing season with GPP data, and see how it impacts tree growth, all together!
// GPP part: one width before the peak ("spring") and one after ("autumn"),
// and the autumn shape is a generalized gaussian (same as model4_assymgaussian_lambda)

// Here, GPP threshold is fixed

functions {

  // Curve for the GPP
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

  // GP helper
  vector gp_pred_rng(array[] real x2,
                     vector y1, array[] real x1,
                     vector mu,
                     real alpha, real rho,
                     real sigma, real delta) {
    int N1 = rows(y1);
    int N2 = size(x2);
    vector[N2] f2;
    {
      matrix[N1, N1] K =   gp_exp_quad_cov(x1, alpha, rho)
                         + diag_matrix(rep_vector(square(sigma), N1));
      matrix[N1, N1] L_K = cholesky_decompose(K);
      vector[N1] L_K_div_y1 = mdivide_left_tri_low(L_K, y1 - mu);
      vector[N1] K_div_y1 = mdivide_right_tri_low(L_K_div_y1', L_K)';
      matrix[N1, N2] k_x1_x2 = gp_exp_quad_cov(x1, x2, alpha, rho);
      vector[N2] f2_mu = mu + (k_x1_x2' * K_div_y1);
      matrix[N1, N2] v_pred = mdivide_left_tri_low(L_K, k_x1_x2);
      matrix[N2, N2] cov_f2 =   gp_exp_quad_cov(x2, alpha, rho)
                              - v_pred' * v_pred
                              + diag_matrix(rep_vector(delta, N2));
      f2 = multi_normal_rng(f2_mu, cov_f2);
    }
    return f2;
  }

}

data {

  // GPP observations
  int<lower=1> N_gpp; // total number of daily GPP observations
  int<lower=1> N_stands; // number of stands
  array[N_stands] int<lower=1> N_years_perstand; // number of years per stand
  int<lower=1> N_stand_years; // total number years x stand
  int<lower=1> N_days; // days per year... fixed to 365 for now
  array[N_stands] int<lower=1> stand_start_idxs; // first year id of each stand
  array[N_stands] int<lower=1> stand_end_idxs; // last year id of each stand
  vector[N_gpp] gpp_obs; // daily GPP observations (ragged)

  real gpp_thresh; // GPP threshold defining SOS and EOS (should be fitted later)

  // Tree ring observations
  int<lower=1> N_rings; // total number of yearly ring widths
  int<lower=1> N_trees; // number of trees
  int<lower=1> N_all_years; // total number of years
  array[N_trees] int<lower=1, upper=N_stands> stand_idxs; // stand id of each tree
  int<lower=1> N_species; // number of species
  array[N_trees] int<lower=1, upper=N_species> species_idxs; // species id of each tree
  array[N_trees] int<lower=1, upper=N_rings> N_years_pertree; // number of observation per tree
  array[N_all_years] real all_years; // observed years
  array[N_rings] real years; // observed years for each tree and each ring
  array[N_rings] int<lower=1, upper=N_all_years> all_years_idxs; // year id for each obs.
  array[N_trees] int<lower=1, upper=N_rings> tree_start_idxs; // first year id of each tree
  array[N_trees] int<lower=1, upper=N_rings> tree_end_idxs; // last year id of each tree

  array[N_rings] int<lower=1, upper=N_stand_years> stand_year_idxs; // stand-year id, to link ring and GPP metric

  vector[N_rings] log_rw_obs; // log of observed ring width per 1 mm

}

transformed data {

  vector[N_days] days_vec = linspaced_vector(N_days, 1, N_days);

  real gsl0 = 210/7; // GSL baseline (weeks)
  real auc0 = 900/100; // AUC baseline (x100 gC m-2)

}

parameters {

  // -------------
  // 1. GPP model
  // -------------

  // stand level
  vector<upper=gpp_thresh>[N_stands] gpp0; // winter GPP, baseline (below the threshold)
  vector<lower=0>[N_stands] sigma_gpp; // observation error (GPP)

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
  vector<lower=1, upper=N_days>[N_stand_years] SOS;
  vector<lower=1, upper=N_days>[N_stand_years] peakday;
  vector<lower=1, upper=N_days>[N_stand_years] EOS;
  vector[N_stand_years] log_gamma;
  vector[N_stand_years] log_lambda_a;

  // ---------------------
  // 2. Tree growth model
  // ---------------------

  real mu_alpha;
  real<lower=0> tau_alpha;
  vector[N_stands] alpha; // log ring width baseline

  vector[N_species] beta_gsl; // GSL slope (per week)
  vector[N_species] beta_auc; // AUC slope (per 100 gC m-2)

  vector<lower=1>[N_species] rho_sp; // lifetime proportional growth scale
  vector<lower=0>[N_species] gamma_sp; // lifetime proportional growth variation

  real<lower=0> sigma; // proportional measurement error (rings)

}

transformed parameters {

  vector[N_stand_years] gamma; // amplitude, gpp0 + gamma > gpp_thresh by construction
  vector[N_stand_years] width_s; // spring width (days), derived from SOS
  vector[N_stand_years] width_a; // autumn width (days), derived from EOS
  vector[N_stand_years] lambda_a = 1 + exp(log_lambda_a); // autumn shape

  // growing-season metrics
  vector[N_stand_years] GSL = EOS - SOS; // (days)
  vector[N_stand_years] GPP_max; // gpp0 + gamma
  vector[N_stand_years] AUC; // integral of the curve between SOS and EOS (gC m-2)

  if (min(peakday - SOS) <= 0 || min(EOS - peakday) <= 0)
    reject("SOS < peakday < EOS required: check inits");

  for (s in 1:N_stands) {

    for (sy in stand_start_idxs[s]:stand_end_idxs[s]) {

      gamma[sy] = (gpp_thresh - gpp0[s]) + exp(log_gamma[sy]);

      // gpp0 + gamma * exp(-0.5 z^2) = gpp_thresh at SOS and EOS
      real q = -2 * log((gpp_thresh - gpp0[s]) / gamma[sy]);
      real z_s = sqrt(q); // spring: Gaussian
      real z_a = pow(q, 1 / lambda_a[sy]); // autumn: generalized Gaussian
      width_s[sy] = (peakday[sy] - SOS[sy]) / z_s;
      width_a[sy] = (EOS[sy] - peakday[sy]) / z_a;

      GPP_max[sy] = gpp0[s] + gamma[sy];

      // spring half (SOS to peak) + autumn half (peak to EOS)
      real AUC_spring = gpp0[s] * (peakday[sy] - SOS[sy]) + gamma[sy] * width_s[sy] * sqrt(2 * pi()) * (0.5 - normal_cdf(SOS[sy] | peakday[sy], width_s[sy]));
      real AUC_fall = gpp0[s] * (EOS[sy] - peakday[sy]) + gamma[sy] * width_a[sy] * pow(2, 1 + 1 / lambda_a[sy]) * tgamma(1 + 1 / lambda_a[sy]) * (gen_norm_cdf(EOS[sy] | peakday[sy], width_a[sy], lambda_a[sy]) - 0.5);

      AUC[sy] = AUC_spring + AUC_fall;
    }
  }

  vector[N_stand_years] gsl_est = GSL / 7; // in weeks
  vector[N_stand_years] auc_est = AUC / 100; // in x100 gC m-2

}

model {

  // -------------
  // 1. GPP model
  // -------------

  gpp0 ~ normal(0, 1);
  sigma_gpp ~ normal(0, 1/2.57);

  mu_SOS ~ normal(110, 20);
  mu_peakday ~ normal(180, 20);
  mu_EOS ~ normal(310, 20);
  mu_log_gamma ~ normal(log(4), 0.75);
  mu_log_lambda_a ~ normal(0, 1); // centred on lambda_a = 2 (Gaussian)

  tau_SOS ~ normal(0, 10);
  tau_peakday ~ normal(0, 10);
  tau_EOS ~ normal(0, 10);
  tau_log_gamma ~ normal(0, 0.25);
  tau_log_lambda_a ~ normal(0, 0.25);

  vector[N_gpp] f; // fitted curve, not saved in output

  for (s in 1:N_stands) {
    for (sy in stand_start_idxs[s]:stand_end_idxs[s]) {

      SOS[sy] ~ normal(mu_SOS[s], tau_SOS);
      peakday[sy] ~ normal(mu_peakday[s], tau_peakday);
      EOS[sy] ~ normal(mu_EOS[s], tau_EOS);
      log_gamma[sy] ~ normal(mu_log_gamma[s], tau_log_gamma);
      log_lambda_a[sy] ~ normal(mu_log_lambda_a[s], tau_log_lambda_a);

      int start = 1 + N_days * (sy - 1);
      int end = N_days * sy;

      f[start:end] = asym_gaussian(days_vec, gpp0[s], gamma[sy], peakday[sy],
                                   width_s[sy], width_a[sy], lambda_a[sy]);

      gpp_obs[start:end] ~ normal(f[start:end], sigma_gpp[s]);
    }
  }

  // ---------------------
  // 2. Tree growth model
  // ---------------------

  array[N_species] matrix[N_all_years, N_all_years] L_cov;
  for (sp in 1:N_species) {
    matrix[N_all_years, N_all_years] cov
        =  gp_exp_quad_cov(all_years, gamma_sp[sp], rho_sp[sp])
        + diag_matrix(rep_vector(square(sigma), N_all_years));

    L_cov[sp] = cholesky_decompose(cov);
  }

  mu_alpha ~ normal(0, 0.69); // 0.2 mm <~ exp(alpha) * 1 mm <~ 5 mm
  tau_alpha ~ normal(0, 0.69);
  alpha ~ normal(mu_alpha, tau_alpha);

  beta_gsl ~ normal(0, log(1.8) / 2.57); // -log(1.8) <~ beta_gsl <~ log(1.8)
  // beta_auc ~ normal(0, log(1.8) / 2.57); // same range, per 100 gC m-2

  rho_sp ~ lognormal(2.6, 0.18); // 10 <~ rho <~ 20
  gamma_sp ~ normal(0, log(10) / 2.57); // 0 <~ gamma <~ log(10)

  sigma ~ normal(0, 0.095 / 2.57); // -log(1.1) <~ sigma <~ +log(1.1)

  for (t in 1:N_trees) {

    array[N_years_pertree[t]] int tree_idxs
    = linspaced_int_array(N_years_pertree[t],
                          tree_start_idxs[t],
                          tree_end_idxs[t]);

    array[N_years_pertree[t]] int stand_year_idxs_tree = stand_year_idxs[tree_idxs];

    int stand_id = stand_idxs[t];
    int species_id = species_idxs[t];

    // L_cov needs to be marginalized to the specific
    // observation years for each tree
    matrix[N_years_pertree[t], N_years_pertree[t]] L_cov_tree = block(L_cov[species_id], 1, 1, N_years_pertree[t], N_years_pertree[t]);

    vector[N_years_pertree[t]] mu = alpha[stand_id] +
    beta_gsl[species_id] * (gsl_est[stand_year_idxs_tree] - gsl0); // +
    // beta_auc[species_id] * (auc_est[stand_year_idxs_tree] - auc0);

    log_rw_obs[tree_idxs] ~ multi_normal_cholesky(mu, L_cov_tree);

  }

}

generated quantities {

  array[N_rings] real log_rw_pred;

  for (t in 1:N_trees) {

    array[N_years_pertree[t]] int tree_idxs = linspaced_int_array(N_years_pertree[t], tree_start_idxs[t], tree_end_idxs[t]);
    array[N_years_pertree[t]] real years_tree = years[tree_idxs];
    array[N_years_pertree[t]] int stand_year_idxs_tree = stand_year_idxs[tree_idxs];

    int stand_id = stand_idxs[t];
    int species_id = species_idxs[t];

    vector[N_years_pertree[t]] mu = alpha[stand_id] +
    beta_gsl[species_id] * (gsl_est[stand_year_idxs_tree] - gsl0); // +
    // beta_auc[species_id] * (auc_est[stand_year_idxs_tree] - auc0);

    vector[N_years_pertree[t]] log_rw = gp_pred_rng(years_tree, log_rw_obs[tree_idxs], years_tree,
                                mu, gamma_sp[species_id], rho_sp[species_id], sigma, 1e-10);

    log_rw_pred[tree_idxs] = normal_rng(log_rw, sigma);

  }

}
