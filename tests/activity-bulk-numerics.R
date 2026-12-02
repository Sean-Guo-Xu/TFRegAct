library(TFRegAct)
sampler <- get('tf_activity_gibbs_ars_cpp', asNamespace('TFRegAct'))

# A four-sample high-count NB example reproduces the pre-9009 ARS failure
# with seed 17. The conditional densities are log-concave; large-count
# cancellation must not cause a false upper-envelope violation.
n <- 4L
anchor <- seq(0.2, 3, length.out = n)
common <- list(N = n, G = 2L,
  Y = cbind(20000L + (seq_len(n) * 7919L) %% 70000L,
            10000L + (seq_len(n) * 6551L) %% 60000L),
  has_condition = FALSE, condition_shift = rep(0, n), activity_anchor = anchor,
  active_prior_probability = rep(0.9, n), sigma_activity = sd(anchor),
  target_center = mean(anchor), target_scale = sd(anchor),
  beta_mean_init = c(-0.08, -0.095), beta_delta_init = c(0, 0),
  beta_prior_mean = c(-0.08, -0.095), beta_prior_variance = c(0.0016, 0.0031),
  beta_prior_sd = sqrt(c(0.0016, 0.0031)), beta_delta_prior_mean = c(0, 0),
  beta_delta_prior_variance = c(0, 0), beta_delta_prior_sd = c(0, 0),
  beta_delta_prior_covariance = c(0, 0))
eta0 <- log(common$Y) - outer((anchor - mean(anchor)) / sd(anchor), common$beta_mean_init)
set.seed(17L)
fit <- sampler(common, eta0, c(19, 7.3),
  list(iter_warmup = 1000L, iter_sampling = 1000L, scale_move_sd = 0.1))
stopifnot(identical(dim(fit$activity_samples), c(4L, 1000L)),
  identical(dim(fit$beta_samples), c(1000L, 2L)),
  all(is.finite(fit$activity_samples)), all(fit$activity_samples >= 0),
  all(is.finite(fit$beta_samples)), all(apply(fit$beta_samples, 2, sd) > 0),
  all(is.finite(fit$log_joint_trace)), fit$ars_proposals > 0,
  fit$ars_rejections < fit$ars_proposals)
message('High-count bulk NB conditional sampling regression passed.')
