library(survival)

set.seed(12345)

# ---------------------------
# Global parameters
# ---------------------------
# Blocks to regenerate even if their folders are complete
#overwrite_blocks <- c("F")     # set to character(0) once done
overwrite_blocks <- character(0)

nsim <- 5000
ftime <- 1.5 # t^*
shape_true <- 1.4 # weibull shape (kappa)
noise_table  <- 0.6 # oracle noise used in the tables (as in the original paper)
noise_levels <- seq(0, 2, by = 0.2) # noise grid for the oracle predictions only
cens_rate <- 0.1   # rate of the exponential censoring in the trial (fixed)
n_ext     <- 2000  # size of the external cohort (fixed)

## Covariate effects on the control-arm log-hazard
beta <- c(X1 = 0.5, X2 = 0.5, X3 = 0.5, X1sq = 0.3)

root_dir <- "/Users/maylis.tran/Documents/These/PPCT_ALS/PPCT_survival_paper/code/simulations/sim_ct_df_vf_5000"
dir.create(root_dir, showWarnings = FALSE, recursive = TRUE)

## Base scenario: every block varies ONE thing around it
base <- list(
  n = 100, # patients per arm
  fc = 0.4, # marginal control-event probability
  ve = 30, # treatment effect (VE = 1 - HR)

  ## parameters for trt effect shape
  nph = "ph", # shape of the treatment effect (PH, delayed, diminishing, crossing)
  td = 0.5, # change point for diminishing effect
  
  ## parameters for censoring
  gamma_c = 0, # dependence of trial censoring on X1
  cens_rate_ext = 0.1, rho_ext = 0,       #censoring in the data used to train the prognostic model 

  shift_mu = 0, shift_sd = 1 # mean and SD for X1 (for covariate shift)
)

## Covariates and linear predictor
gen_X <- function(n, x1_mean = 0, x1_sd = 1) {
  data.frame(X1 = rnorm(n, x1_mean, x1_sd),
             X2 = rbinom(n, 1, 0.5),
             X3 = rnorm(n))
}

lin_pred <- function(X) {
  b <- unname(beta)
  as.numeric(b[1] * X$X1 + b[2] * X$X2 + b[3] * X$X3 + b[4] * (X$X1^2 - 1)) # non linear in X1 
}

## Cumulative hazards (baseline, i.e. for eta = 0) and their inverses
##    S_a(t | X) = exp(-exp(eta) * H_a(t))
H0     <- function(t, lambda0) (t / lambda0)^shape_true
H0_inv <- function(h, lambda0) lambda0 * h^(1 / shape_true)

H1 <- function(t, par) {
  h0  <- H0(t, par$lambda0)
  htd <- H0(par$td, par$lambda0)
  switch(par$nph,
    ph          = par$hr * h0, # exactly old formula
    #delayed     = ifelse(t < par$td, h0, htd + par$hr * (h0 - htd)),      # HR = 1 then HR
    diminishing = ifelse(t < par$td, par$hr * h0, par$hr * htd + (h0 - htd)), # HR then 1
    #crossing    = (t / par$lambda1)^par$shape1                            # different shape
  )
}

H1_inv <- function(h, par) {
  htd <- H0(par$td, par$lambda0)
  switch(par$nph,
    ph          = H0_inv(h / par$hr, par$lambda0),
    #delayed     = ifelse(h < htd, H0_inv(h, par$lambda0),
    #                     H0_inv(htd + (h - htd) / par$hr, par$lambda0)),
    diminishing = ifelse(h < par$hr * htd, H0_inv(h / par$hr, par$lambda0),
                         H0_inv(htd + h - par$hr * htd, par$lambda0)),
    #crossing    = par$lambda1 * h^(1 / par$shape1)
  )
}

## Calibration of lambda0 and true (marginal) ATE
# Gauss-Hermite nodes/weights for E[f(Z)], Z ~ N(0,1) (Golub-Welsch algorithm)
gh_normal <- function(m) {                  # Gauss-Hermite nodes/weights for E[g(Z)], Z ~ N(0,1)
  J <- matrix(0, m, m); off <- sqrt(1:(m - 1))
  J[cbind(1:(m - 1), 2:m)] <- off; J[cbind(2:m, 1:(m - 1))] <- off
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}
gq   <- gh_normal(40)
Q    <- expand.grid(i1 = 1:40, X2 = 0:1, i3 = 1:40)
Q$X1 <- gq$x[Q$i1]; Q$X3 <- gq$x[Q$i3]
w_q   <- gq$w[Q$i1] * gq$w[Q$i3] * 0.5      # weights sum to 1
eta_q <- lin_pred(Q)

marg_S <- function(t, Hfun) sapply(t, function(tt) sum(w_q * exp(-exp(eta_q) * Hfun(tt))))

get_scale_marginal <- function(fc) {        # solve S_0(t*) = 1 - p
  f <- function(logl) marg_S(ftime, function(tt) H0(tt, exp(logl))) - (1 - fc)
  exp(uniroot(f, log(ftime) + c(-10, 10), tol = 1e-12)$root)
}

compute_truth <- function(par) {
  S0  <- function(t) marg_S(t, function(tt) H0(tt, par$lambda0))
  S1  <- function(t) marg_S(t, function(tt) H1(tt, par))
  brk <- if (par$nph == "ph") c(0, ftime) else c(0, par$td, ftime)   # split at the kink
  integ <- function(S) sum(sapply(seq_len(length(brk) - 1), function(k)
    integrate(S, brk[k], brk[k + 1], rel.tol = 1e-10, subdivisions = 1000)$value))
  r0 <- integ(S0); r1 <- integ(S1)
  list(rmst0 = r0, rmst1 = r1, ate = r1 - r0, S0_tstar = S0(ftime))
}

# Diagnostic: oracle C-index of the linear predictor (report in the paper)
set.seed(1)
X_chk <- gen_X(1e5); eta_chk <- lin_pred(X_chk)
T_chk <- H0_inv(-log(runif(1e5)) * exp(-eta_chk), 1)
cat("Oracle C-index:", round(concordance(Surv(T_chk) ~ eta_chk, reverse = TRUE)$concordance, 3), "\n")


## External prognostic models
fit_external_models <- function(par) {
  Xe    <- gen_X(n_ext, par$shift_mu, par$shift_sd)        # covariate shift: shift_mu
  eta_e <- lin_pred(Xe)                   
  Te    <- H0_inv(-log(runif(n_ext)) * exp(-eta_e), par$lambda0) # control patients
  Ce    <- rexp(n_ext, par$cens_rate_ext)                      # independent censoring
  ext   <- data.frame(Xe, time  = pmin(Te, Ce, ftime),
                          event = as.integer(Te <= Ce & Te <= ftime))
  list(
    correct     = survreg(Surv(time, event) ~ X1 + I(X1^2) + X2 + X3, ext, dist = "weibull"),
    omit_X3     = survreg(Surv(time, event) ~ X1 + I(X1^2) + X2,      ext, dist = "weibull"),
    linear      = survreg(Surv(time, event) ~ X1 + X2 + X3,           ext, dist = "weibull"),
    exponential = survreg(Surv(time, event) ~ X1 + I(X1^2) + X2 + X3, ext, dist = "exponential")
  )
}
# Predicted RMST: integral of the predicted survival curve up to t*
predict_rmst <- function(fit, newX) {
  lp <- predict(fit, newdata = newX, type = "lp")
  t_grid <- seq(0, ftime, length.out = 301)
  z <- outer(-lp, log(pmax(t_grid, 1e-10)), "+") / fit$scale
  S <- if (fit$dist == "lognormal") pnorm(-z) else exp(-exp(z))
  rowSums((S[, -1] + S[, -ncol(S)]) / 2) * diff(t_grid)[1]
}

## One simulated trial (= one CSV file)
simulate_one <- function(par) {
  n <- par$n
  # ---- Observed trial data ----
  X     <- gen_X(2 * n)
  eta   <- lin_pred(X)
  group <- c(rep(0, n), rep(1, n))
  U     <- runif(2 * n)
  E     <- -log(U) * exp(-eta)             # H_a(T) = E, target cumulative hazard
  T0    <- H0_inv(E, par$lambda0)          # placebo potential outcome
  T1    <- H1_inv(E, par)                  # treated potential outcome
  T_obs <- ifelse(group == 1, T1, T0)   # actual observed potential outcome (trt assignment)

  trt   <- as.numeric(group == 1)           # informative censoring in treated arm only
  C_obs <- rexp(2 * n, cens_rate * exp(par$gamma_c * X$X1 * trt)) # censoring dependent of X1 if gamma_c!=0
  trial <- data.frame(id = 1:(2 * n), group = group, X,
                      time_obs  = pmin(T_obs, C_obs, ftime),
                      event_obs = as.integer(T_obs <= C_obs & T_obs <= ftime))

  blocks <- list()
  add    <- function(model, s, pred)
    blocks[[length(blocks) + 1]] <<- data.frame(trial, model = model, noise = s, pred = pred)
  sigmas <- if (par$noise_graph) noise_levels else noise_table
  eps    <- rnorm(2 * n)                    # common noise draw across sigma (smooth curves)
  
  # ---- (a) Oracle predictions (+ noise grid for the figure) ----
  for (s in sigmas) add("oracle", s, pmin(T0 * exp(s * eps), ftime))
  
  # ---- (b) External models: predicted RMST from covariates ----
  fits   <- fit_external_models(par)
  R_pred <- lapply(fits, predict_rmst, newX = X)
  for (m in names(R_pred)) add(m, 0, R_pred[[m]])

  do.call(rbind, blocks)
}

## Scenario runner 
scen_folder <- function(sc) sprintf(
  "sim_n%d_p%.2f_te%d_%s_gc%.1f_cext%.2f_shift%.1f-%.1f",
  sc$n, sc$fc, sc$ve, sc$nph, sc$gamma_c,
  sc$cens_rate_ext, sc$shift_mu, sc$shift_sd)

index_file <- file.path(root_dir, "scenarios.csv")

# rbind that tolerates different columns (fills missing ones with NA)
rbind_fill <- function(a, b) {
  cols <- union(names(a), names(b))
  for (cl in setdiff(cols, names(a))) a[[cl]] <- NA
  for (cl in setdiff(cols, names(b))) b[[cl]] <- NA
  rbind(a[cols], b[cols])
}

# deterministic seed from the folder name (independent of run order)
seed_from_name <- function(s) {
  v <- utf8ToInt(s)
  as.integer(sum(v * seq_along(v)) %% 1e8) + 12345L
}

run_scenario <- function(sc, block) {
  par         <- sc
  par$hr      <- 1 - sc$ve / 100
  par$lambda0 <- get_scale_marginal(sc$fc)
  truth       <- compute_truth(par)
  
  folder      <- scen_folder(sc)
  
  # full oracle noise grid only for the base scenario with n = 100 (power-vs-noise figure)
  par$noise_graph <- identical(folder, scen_folder(modifyList(base, list(n = 100))))
  
  folder_path <- file.path(root_dir, folder)
  dir.create(folder_path, showWarnings = FALSE)
  cat(sprintf("[%s] %s | S0(t*) = %.4f (target %.4f) | true ATE = %.5f\n",
              block, folder, truth$S0_tstar, 1 - sc$fc, truth$ate))
  
  n_done <- length(list.files(folder_path, pattern = "^sim_\\d+\\.csv$"))
  if (n_done < nsim || block %in% overwrite_blocks) {
    set.seed(seed_from_name(folder))
    for (i in 1:nsim) {
      if (i %% 250 == 0) cat("   i =", i, "\n")
      write.csv(simulate_one(par), sprintf("%s/sim_%04d.csv", folder_path, i), row.names = FALSE)
    }
  }
  
  # ---- update the index on disk (no duplicates, keeps other blocks) ----
  new_row <- as.data.frame(c(
    list(block = block, folder = folder), sc,
    list(lambda0 = par$lambda0, rmst0 = truth$rmst0, rmst1 = truth$rmst1, true_ate = truth$ate)))
  
  idx <- if (file.exists(index_file)) read.csv(index_file, stringsAsFactors = FALSE) else NULL
  if (!is.null(idx)) {
    idx <- idx[!(idx$block == block & idx$folder == folder), , drop = FALSE]
    idx <- rbind_fill(idx, new_row)
  } else idx <- new_row
  write.csv(idx, index_file, row.names = FALSE)
}

# ===========================================================
# Scenario A — vary fc (control event probability)
# ===========================================================
for (n in c(30, 100, 500)) for (fc in c(0.1, 0.2, 0.4, 0.6, 0.8))
  run_scenario(modifyList(base, list(n = n, fc = fc)), "A")

# ===========================================================
# Scenario B — vary TE, including TE = 0 (Type I error, PH null)
# ===========================================================
for (n in c(30, 100, 500)) for (ve in c(0, 10, 20, 30, 40, 60, 80))
  run_scenario(modifyList(base, list(n = n, ve = ve)), "B")

# ===========================================================
# Scenario C — vary prediction/external censoring rate
# ===========================================================
for (n in c(30, 100, 500)) for (ce in c(0.05, 0.1, 0.2))
  run_scenario(modifyList(base, list(n = n, cens_rate_ext = ce)), "C")


# ===========================================================
# Scenario D — non-proportional hazards 
# ===========================================================
for (n in c(30, 100, 500)) for (nph in c("diminishing"))
  run_scenario(modifyList(base, list(n = n, nph = nph)), "D")


# ===========================================================
# Scenario E — external model quality / transportability 
# ===========================================================
ext_variations <- list(
  list(shift_mu = 1,   shift_sd = 1),     # moderate covariate shift
  list(shift_mu = 1.5, shift_sd = 0.5))   # limited overlap
for (n in c(30, 100, 500)) for (v in ext_variations)
  run_scenario(modifyList(base, c(list(n = n), v)), "E")

# ===========================================================
# Scenario F — censoring in the trial 
# ===========================================================
cens_variations <- list(
  list(gamma_c = 1.5))     # treated: censoring depends on X1
for (n in c(30, 100, 500)) for (v in cens_variations)
  run_scenario(modifyList(base, c(list(n = n), v)), "F")

cat("✔ All simulations created. Index:", file.path(root_dir, "scenarios.csv"), "\n")