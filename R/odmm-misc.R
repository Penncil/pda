# Copyright 2026 Penn Computing Inference Learning (PennCIL) lab
#       https://penncil.med.upenn.edu/team/
# This file is part of pda
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# Supporting code for ODMM (one-shot distributed majorization-minimization
# algorithm for federated clustering via latent class model). Step functions are in ODMM.R.
#
# Data layout
# -----------
# * Local data at one site: a n_k x J binary matrix (columns = items).
# * beta is S x J (item-response probabilities per latent class).
# * gamma is K x S (class proportions per site); gamma[k, ] is site k's row.
# * Latent classes are reordered so that beta[, 1] is ascending.

# ===========================================================================
# Log-likelihoods
# ===========================================================================

# Log-likelihood of one site's data, given beta (S x J) and that site's class
# proportions my_gammak (length S).
odmm_single_loglk <- function(my_beta, my_gammak, local_data,
                              S = nrow(my_beta), J = ncol(local_data)) {
  n_k <- nrow(local_data)
  res <- 0
  for (i in 1:n_k) {
    temp_lk <- rep(1, S)
    for (s in 1:S) {
      for (j in 1:J) {
        if (local_data[i, j] == 1) {
          temp_lk[s] <- temp_lk[s] * my_beta[s, j]
        } else {
          temp_lk[s] <- temp_lk[s] * (1 - my_beta[s, j])
        }
      }
      temp_lk[s] <- temp_lk[s] * my_gammak[s]
    }
    res <- res + log(sum(temp_lk))
  }
  return(res)
}


# Same as odmm_single_loglk, but parameterized by a flat local theta
# theta_k = c(c(beta), c(gammak)) of length S*J + S (used by numDeriv).
odmm_local_loglk <- function(theta_k, local_data, S, J = ncol(local_data)) {
  my_beta   <- matrix(theta_k[1:(S * J)], S, J)
  my_gammak <- theta_k[(S * J + 1):(S * J + S)]
  odmm_single_loglk(my_beta = my_beta, my_gammak = my_gammak,
                    local_data = local_data, S = S, J = J)
}


# ===========================================================================
# MM surrogate for beta
# ===========================================================================

# Majorizing surrogate for beta in the MM step (to be maximized).
odmm_my_Q <- function(my_beta, mat_A, mat_B,
                      L_beta, LL_beta, LL_beta_full,
                      old_theta, initial_theta, old_beta_vec,
                      S, J) {
  mat_beta <- matrix(my_beta, S, J)
  res1 <- sum(mat_A * log(mat_beta) + mat_B * log(1 - mat_beta))
  res2 <- sum((L_beta + c(LL_beta_full %*% (old_theta - initial_theta))) *
                (my_beta - old_beta_vec)) +
          t(my_beta - old_beta_vec) %*% LL_beta %*% (my_beta - old_beta_vec)
  return(c(res1 + res2))
}


# ===========================================================================
# EM building blocks (single site)
# ===========================================================================

# E-step at one site: n_k x S matrix of posterior class probabilities.
odmm_compute_cond_exp <- function(beta, gammak, local_data,
                                  S = nrow(beta), J = ncol(local_data)) {
  n_k <- nrow(local_data)
  cond_exp <- matrix(NA, n_k, S)
  for (i in 1:n_k) {
    temp_lk <- rep(1, S)
    for (s in 1:S) {
      for (j in 1:J) {
        if (local_data[i, j] == 1) {
          temp_lk[s] <- temp_lk[s] * beta[s, j]
        } else {
          temp_lk[s] <- temp_lk[s] * (1 - beta[s, j])
        }
      }
      temp_lk[s] <- temp_lk[s] * gammak[s]
    }
    cond_exp[i, ] <- temp_lk / sum(temp_lk)
  }
  cond_exp
}


# beta M-step using one site's data only.
odmm_mstep_beta_local <- function(local_data, cond_exp,
                                  S = ncol(cond_exp), J = ncol(local_data)) {
  new_beta <- matrix(NA, S, J)
  for (s in 1:S) {
    yw_A <- apply(local_data       * cond_exp[, s], MARGIN = 2, sum)
    yw_B <- apply((1 - local_data) * cond_exp[, s], MARGIN = 2, sum)
    new_beta[s, ] <- yw_A / (yw_A + yw_B)
  }
  new_beta
}


# Full EM at one site, updating beta and gamma_k. Classes are reordered so
# that beta[, 1] is ascending.
odmm_local_EM_site <- function(local_data,
                               initial_beta, initial_gammak,
                               S = nrow(initial_beta), J = ncol(local_data),
                               Tol = 1e-4, max_iter = 1000) {
  n_k <- nrow(local_data)

  old_beta   <- initial_beta
  old_gammak <- initial_gammak

  ite <- 0
  movement <- Inf
  new_beta   <- old_beta
  new_gammak <- old_gammak

  while ((movement > Tol) & (ite < max_iter)) {
    cond_exp   <- odmm_compute_cond_exp(old_beta, old_gammak, local_data, S, J)
    new_gammak <- apply(cond_exp, MARGIN = 2, sum) / n_k
    new_beta   <- odmm_mstep_beta_local(local_data, cond_exp, S, J)

    movement <- c(c(new_beta), new_gammak) - c(c(old_beta), old_gammak)
    movement <- sqrt(sum(movement^2))

    old_beta   <- new_beta
    old_gammak <- new_gammak

    ite <- ite + 1
  }

  adj_order  <- order(new_beta[, 1])
  new_beta   <- new_beta[adj_order, ]
  new_gammak <- new_gammak[adj_order]

  list(beta = new_beta, gammak = new_gammak, iterations = ite)
}


# EM at one site with beta fixed: only gamma_k is updated.
odmm_local_EM_gamma_only <- function(local_data, fixed_beta, initial_gammak,
                                     S = nrow(fixed_beta), J = ncol(local_data),
                                     Tol = 1e-4, max_iter = 1000) {
  n_k <- nrow(local_data)

  old_gammak <- initial_gammak

  ite <- 0
  movement <- Inf
  new_gammak <- old_gammak

  while ((movement > Tol) & (ite < max_iter)) {
    cond_exp   <- odmm_compute_cond_exp(fixed_beta, old_gammak, local_data, S, J)
    new_gammak <- apply(cond_exp, MARGIN = 2, sum) / n_k

    # beta is fixed; movement is kept in the same form as the original code
    movement <- c(c(fixed_beta), new_gammak) - c(c(fixed_beta), old_gammak)
    movement <- sqrt(sum(movement^2))

    old_gammak <- new_gammak

    ite <- ite + 1
  }

  list(gammak = new_gammak, iterations = ite)
}


# ===========================================================================
# Site-level gradient and Hessian (used for the surrogate at the lead site)
# ===========================================================================

# Gradient and Hessian of site k's log-likelihood at theta_k =
# c(beta, gammak), using only that site's data.
odmm_compute_site_grad_hess <- function(local_data, initial_beta, initial_gammak,
                                        S = nrow(initial_beta),
                                        J = ncol(local_data)) {
  theta_k <- c(c(initial_beta), c(initial_gammak))
  list(
    grad = numDeriv::grad(func = odmm_local_loglk, x = theta_k,
                          local_data = local_data, S = S, J = J),
    hess = numDeriv::hessian(func = odmm_local_loglk, x = theta_k,
                             local_data = local_data, S = S, J = J)
  )
}


# ===========================================================================
# MM estimator at the lead site
# ===========================================================================

# Aggregates per-site gradients and Hessians into the full-theta layout and
# runs the MM iteration. The lead site (site 1 here) updates its beta block
# by majorization on its own data; sites 2..K enter only through the
# aggregated quadratic surrogate. Gamma of sites 2..K is updated by
# solve.QP under the constraints sum(gamma_k) = 1 and gamma_k >= gamma_lower.
#
# Inputs:
#   local_data1   : lead site data, n_1 x J
#   grad_list     : list of length K; element k (k >= 2) is the length
#                   (S*J + S) gradient at site k
#   hess_list     : list of length K; element k (k >= 2) is the
#                   (S*J + S) x (S*J + S) Hessian at site k
#   initial_beta  : S x J expansion point (average of site betas)
#   initial_gamma : K x S expansion point for gamma
#   start_beta    : S x J starting value for the MM iteration
#   start_gamma   : K x S starting value for the MM iteration
#
# Requires: quadprog::solve.QP
odmm_MM_estimation <- function(local_data1,
                               grad_list, hess_list,
                               initial_beta, initial_gamma,
                               start_beta, start_gamma,
                               K = nrow(initial_gamma),
                               S = nrow(initial_beta),
                               J = ncol(local_data1),
                               Tol = 1e-4, max_iter = 1000,
                               beta_lower = 0.01, beta_upper = 0.99,
                               gamma_lower = 1e-2) {
  # 1. Embed each site's (beta, gamma_k) blocks into the full theta vector
  #    theta = c(c(beta), c(t(gamma))). Cross-site gamma blocks are 0.
  p_full <- S * J + K * S
  total_grad <- rep(0, p_full)
  total_hess <- matrix(0, p_full, p_full)

  beta_idx <- 1:(S * J)
  gamma_idx_of <- function(k) (S * J + 1 + (k - 1) * S):(S * J + k * S)
  loc_beta_idx  <- 1:(S * J)
  loc_gamma_idx <- (S * J + 1):(S * J + S)

  for (k in 2:K) {
    g_k <- grad_list[[k]]
    H_k <- hess_list[[k]]
    g_idx <- gamma_idx_of(k)

    total_grad[beta_idx] <- total_grad[beta_idx] + g_k[loc_beta_idx]
    total_grad[g_idx]    <- g_k[loc_gamma_idx]

    total_hess[beta_idx, beta_idx] <-
      total_hess[beta_idx, beta_idx] + H_k[loc_beta_idx, loc_beta_idx]

    total_hess[beta_idx, g_idx] <- H_k[loc_beta_idx, loc_gamma_idx]
    total_hess[g_idx, beta_idx] <- H_k[loc_gamma_idx, loc_beta_idx]
    total_hess[g_idx, g_idx]    <- H_k[loc_gamma_idx, loc_gamma_idx]
  }

  initial_theta <- c(c(initial_beta), c(t(initial_gamma)))

  L_beta       <- total_grad[1:(S * J)]
  LL_beta      <- total_hess[1:(S * J), 1:(S * J)]
  LL_beta_full <- total_hess[1:(S * J), ]

  L_gamma_list       <- as.list(rep(NA, K))
  LL_gamma_full_list <- as.list(rep(NA, K))
  LL_gamma_list      <- as.list(rep(NA, K))
  for (k in 2:K) {
    g_idx <- gamma_idx_of(k)
    L_gamma_list[[k]]       <- total_grad[g_idx]
    LL_gamma_full_list[[k]] <- total_hess[g_idx, c(beta_idx, g_idx)]
    LL_gamma_list[[k]]      <- total_hess[g_idx, g_idx]
  }

  # 2. MM main loop
  n1 <- nrow(local_data1)

  old_beta     <- start_beta
  old_gamma    <- start_gamma
  old_beta_vec <- c(old_beta)
  old_theta    <- c(c(old_beta), c(t(old_gamma)))

  Amat <- cbind(rep(1, S), diag(rep(1, S)))
  bvec <- c(1, rep(gamma_lower, S))

  ite <- 0
  movement <- Inf
  new_beta  <- old_beta
  new_gamma <- old_gamma

  while ((movement > Tol) & (ite < max_iter)) {
    # E-step at the lead site
    cond_exp <- odmm_compute_cond_exp(old_beta, old_gamma[1, ], local_data1, S, J)

    # M-step for beta: majorization at the lead site
    mat_A <- matrix(NA, S, J)
    mat_B <- matrix(NA, S, J)
    for (s in 1:S) {
      mat_A[s, ] <- apply(local_data1       * cond_exp[, s], MARGIN = 2, sum)
      mat_B[s, ] <- apply((1 - local_data1) * cond_exp[, s], MARGIN = 2, sum)
    }

    ite_res <- optim(par = c(old_beta), fn = odmm_my_Q,
                     method = "L-BFGS-B",
                     lower = rep(beta_lower, S * J),
                     upper = rep(beta_upper, S * J),
                     control = list(fnscale = -1),
                     mat_A = mat_A, mat_B = mat_B,
                     L_beta = L_beta, LL_beta = LL_beta,
                     LL_beta_full = LL_beta_full,
                     old_theta = old_theta,
                     initial_theta = initial_theta,
                     old_beta_vec = old_beta_vec,
                     S = S, J = J)
    new_beta <- matrix(ite_res$par, S, J)

    # M-step for gamma
    new_gamma <- old_gamma
    new_gamma[1, ] <- apply(cond_exp, MARGIN = 2, sum) / n1

    for (k in 2:K) {
      old_thetak     <- c(c(old_beta),     c(old_gamma[k, ]))
      initial_thetak <- c(c(initial_beta), c(initial_gamma[k, ]))

      linear_term <- L_gamma_list[[k]] +
                     c(LL_gamma_full_list[[k]] %*% (old_thetak - initial_thetak)) -
                     2 * LL_gamma_list[[k]] %*% c(old_gamma[k, ])
      quad_term   <- LL_gamma_list[[k]]

      new_gamma[k, ] <- quadprog::solve.QP(Dmat = -2 * quad_term,
                                           dvec = c(linear_term),
                                           Amat = Amat, bvec = bvec,
                                           meq = 1)$solution
    }

    movement <- c(c(new_beta), c(new_gamma)) - c(c(old_beta), c(old_gamma))
    movement <- sqrt(sum(movement^2))

    old_beta     <- new_beta
    old_gamma    <- new_gamma
    old_beta_vec <- c(old_beta)
    old_theta    <- c(c(old_beta), c(t(old_gamma)))

    ite <- ite + 1
  }

  adj_order <- order(new_beta[, 1])
  new_beta  <- new_beta[adj_order, ]
  new_gamma <- new_gamma[, adj_order]

  list(beta = new_beta, gamma = new_gamma, iterations = ite)
}


# ===========================================================================
# Pooled clustering benchmark (individual-level data from all sites)
# ===========================================================================

# Log-likelihood pooled over all sites. obs_data is a list of site matrices,
# my_gamma is K x S.
odmm_pool_loglk <- function(my_beta, my_gamma, obs_data,
                            K = length(obs_data),
                            S = nrow(my_beta),
                            J = ncol(obs_data[[1]])) {
  res <- 0
  for (k in 1:K) {
    res <- res + odmm_single_loglk(my_beta = my_beta,
                                   my_gammak = my_gamma[k, ],
                                   local_data = obs_data[[k]],
                                   S = S, J = J)
  }
  return(res)
}


# beta M-step pooling sufficient statistics across all sites.
# cond_exp_list[[k]] is the n_k x S posterior class matrix at site k.
odmm_mstep_beta_pool <- function(obs_data, cond_exp_list,
                                 K = length(obs_data),
                                 S = ncol(cond_exp_list[[1]]),
                                 J = ncol(obs_data[[1]])) {
  new_beta <- matrix(NA, S, J)
  for (s in 1:S) {
    yw_A <- rep(0, J)
    yw_B <- rep(0, J)
    for (k in 1:K) {
      yw_A <- yw_A + apply(obs_data[[k]]       * cond_exp_list[[k]][, s],
                           MARGIN = 2, sum)
      yw_B <- yw_B + apply((1 - obs_data[[k]]) * cond_exp_list[[k]][, s],
                           MARGIN = 2, sum)
    }
    new_beta[s, ] <- yw_A / (yw_A + yw_B)
  }
  new_beta
}


# EM on the pooled individual-level data from all sites: the benchmark that
# ODMM is compared against. Classes are reordered so that beta[, 1] is
# ascending; gamma columns are permuted to match.
odmm_pool_EM <- function(obs_data, initial_beta, initial_gamma,
                         K = length(obs_data),
                         S = nrow(initial_beta),
                         J = ncol(obs_data[[1]]),
                         Tol = 1e-4, max_iter = 1000) {
  old_beta  <- initial_beta
  old_gamma <- initial_gamma
  cond_exp_list <- vector("list", K)

  ite <- 0
  movement <- Inf
  new_beta  <- old_beta
  new_gamma <- old_gamma

  while ((movement > Tol) & (ite < max_iter)) {
    # E-step at every site
    for (k in 1:K) {
      cond_exp_list[[k]] <- odmm_compute_cond_exp(old_beta, old_gamma[k, ],
                                                  obs_data[[k]], S, J)
    }

    # M-step: gamma per site
    new_gamma <- old_gamma
    for (k in 1:K) {
      new_gamma[k, ] <- apply(cond_exp_list[[k]], MARGIN = 2, sum) /
                         nrow(obs_data[[k]])
    }

    # M-step: beta pooled
    new_beta <- odmm_mstep_beta_pool(obs_data, cond_exp_list, K, S, J)

    movement <- c(c(new_beta), c(new_gamma)) - c(c(old_beta), c(old_gamma))
    movement <- sqrt(sum(movement^2))

    old_beta  <- new_beta
    old_gamma <- new_gamma

    ite <- ite + 1
  }

  adj_order <- order(new_beta[, 1])
  new_beta  <- new_beta[adj_order, ]
  new_gamma <- new_gamma[, adj_order]

  list(beta = new_beta, gamma = new_gamma, iterations = ite)
}


# Converts a JSON-read list of rows (or a matrix) to a numeric matrix.
odmm_as_matrix <- function(x) {
  if (is.matrix(x)) return(x)
  do.call(rbind, lapply(x, as.numeric))
}
