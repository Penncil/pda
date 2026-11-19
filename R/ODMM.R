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


# set in pda() ?
ODMM.steps <- c('initialize', 'derive', 'estimate')
ODMM.family <- 'latentclass'

# ODMM: one-shot distributed majorization-minimization (MM) algorithm for
# federated clustering via latent class model (binary items).
#
# Model (manuscript Section 7.1): at site k, individual i belongs to one of S
# latent classes with site-specific proportions gamma_k = (gamma_k1..gamma_kS).
# Given class s, the J binary items are independent Bernoulli(beta_sj). The
# item probabilities beta (S x J) are shared across sites; gamma_k is local.
#
# Algorithm (manuscript Algorithm 2). Communication uses a fixed number of
# rounds, so the method is one-shot in the sense of the manuscript:
#   - initialize: every site fits EM on its own data, from the common start
#     (control$initial_beta, control$initial_gamma[k, ]). Each site sends its
#     local beta and gamma to the lead site.
#   - between initialize and derive (done by pda() in the final design): the
#     lead site averages the site betas into control$ave_beta, which serves as
#     the initial estimate of beta for the later steps.
#   - derive: each collaborating site k >= 2 refreshes gamma_k with beta fixed
#     at control$ave_beta, then sends its gradient and Hessian of the local
#     log-likelihood at (beta, gamma_k) to the lead site. These are the only
#     cross-site quantities transmitted.
#   - estimate: the lead site runs the MM iteration on the surrogate
#     log-likelihood (manuscript Section 5), updating beta and gamma by
#     majorization on its own data plus the aggregated gradient and Hessian of
#     the other sites.
#
# Control fields used:
#   control$variables       : names of the J binary item columns in ipdata
#   control$S               : number of latent classes
#   control$sites           : site ids, in the order of rows of initial_gamma
#   control$lead_site       : site id of the lead site
#   control$initial_beta    : S x J common starting value for beta
#   control$initial_gamma   : K x S starting value for gamma (rows follow sites)
#   control$ave_beta        : S x J average of site betas, used as the initial
#                             estimate of beta; needed by derive and estimate
#
# ipdata at each site: data frame of 0/1 item columns named by
# control$variables. No outcome column is used.
#
# Step functions are in this file; supporting MM and EM code is in
# odmm-misc.R.

#' @useDynLib pda
#' @title ODMM initialize
#'
#' @usage ODMM.initialize(ipdata, control, config)
#' @param ipdata local binary item data (n_k x J data frame, 0/1 columns)
#' @param control pda control data
#' @param config local site configuration
#'
#' @details Each site runs EM on its own data from the common starting values
#'   (manuscript Algorithm 2, step 1-2 for the lead and step 2 for the other
#'   sites). Latent classes are reordered so that beta[, 1] is ascending.
#'
#' @references Wang Y, Hu J, Dai X, Carroll RJ, Chen Y. On MM Algorithms for
#'   Decentralized Data. Manuscript (Journal of Machine Learning Research, 2026).
#' @return list(beta, gammak, site, site_size, iterations)
#' @keywords internal
ODMM.initialize <- function(ipdata, control, config){
  obs <- as.matrix(as.data.frame(ipdata)[, control$variables, drop = FALSE])
  k <- match(config$site_id, control$sites)

  fit <- odmm_local_EM_site(local_data = obs,
                            initial_beta = odmm_as_matrix(control$initial_beta),
                            initial_gammak = odmm_as_matrix(control$initial_gamma)[k, ])

  init <- list(beta = fit$beta,
               gammak = fit$gammak,
               site = config$site_id,
               site_size = nrow(obs),
               iterations = fit$iterations)
  return(init)
}


#' @useDynLib pda
#' @title ODMM derive
#'
#' @usage ODMM.derive(ipdata, control, config)
#' @param ipdata local binary item data (n_k x J data frame, 0/1 columns)
#' @param control pda control data
#' @param config local site configuration
#'
#' @details Collaborating sites k >= 2 refresh gamma_k with beta fixed at the
#'   cross-site average control$ave_beta (manuscript Algorithm 2, step 2), then
#'   compute the gradient and Hessian of their local log-likelihood at
#'   theta_k = (beta, gamma_k). The lead site returns only its identifiers,
#'   since its quantities enter the estimate step directly.
#'
#' @return For a collaborating site: list(site, site_size, gammak, grad, hess).
#'   For the lead site: list(site, site_size).
#' @keywords internal
ODMM.derive <- function(ipdata, control, config){
  obs <- as.matrix(as.data.frame(ipdata)[, control$variables, drop = FALSE])

  if (config$site_id == control$lead_site) {
    return(list(site = config$site_id, site_size = nrow(obs)))
  }

  beta_bar <- odmm_as_matrix(control$ave_beta)

  # gamma_k is refreshed from this site's own initialize (local EM) result
  init_own <- pdaGet(paste0(config$site_id, '_initialize'), config)

  fit <- odmm_local_EM_gamma_only(local_data = obs,
                                  fixed_beta = beta_bar,
                                  initial_gammak = init_own$gammak)

  res <- odmm_compute_site_grad_hess(local_data = obs,
                                     initial_beta = beta_bar,
                                     initial_gammak = fit$gammak)

  derivatives <- list(site = config$site_id,
                      site_size = nrow(obs),
                      gammak = fit$gammak,
                      grad = res$grad,
                      hess = res$hess)
  return(derivatives)
}


#' @useDynLib pda
#' @title ODMM estimation
#'
#' @usage ODMM.estimate(ipdata, control, config)
#' @param ipdata local binary item data at the lead site
#' @param control pda control data
#' @param config cloud configuration
#'
#' @details Run at the lead site. Combines the lead site's own data with the
#'   gradients and Hessians from all collaborating sites, then runs the MM
#'   iteration (manuscript Section 5.2, Algorithm 2 steps 3-14). Beta is
#'   updated by majorization; gamma of the lead site by its closed form; gamma
#'   of the other sites by a quadratic program with the sum-to-one and lower
#'   bound constraints.
#'
#' @return list(beta, gamma, iterations) where beta is S x J and gamma is K x S,
#'   with rows in the order of control$sites.
#' @keywords internal
ODMM.estimate <- function(ipdata, control, config){
  obs1 <- as.matrix(as.data.frame(ipdata)[, control$variables, drop = FALSE])
  S <- control$S
  J <- ncol(obs1)

  # odmm_MM_estimation treats the lead site as row 1 of gamma and as the
  # first element of grad_list, so reorder the sites with the lead first.
  sites_ord <- c(control$lead_site, setdiff(control$sites, control$lead_site))
  K <- length(sites_ord)

  # lead site's initialize output gives its local beta and gamma
  init_lead <- pdaGet(paste0(control$lead_site, '_initialize'), config)

  initial_gamma <- odmm_as_matrix(control$initial_gamma)[match(sites_ord, control$sites), , drop = FALSE]
  initial_gamma[1, ] <- init_lead$gammak

  grad_list <- vector("list", K)
  hess_list <- vector("list", K)
  for (k in 2:K) {
    der_k <- pdaGet(paste0(sites_ord[k], '_derive'), config)
    initial_gamma[k, ] <- der_k$gammak
    grad_list[[k]] <- der_k$grad
    hess_list[[k]] <- der_k$hess
  }

  mm_fit <- odmm_MM_estimation(local_data1 = obs1,
                               grad_list = grad_list,
                               hess_list = hess_list,
                               initial_beta = odmm_as_matrix(control$ave_beta),
                               initial_gamma = initial_gamma,
                               start_beta = odmm_as_matrix(init_lead$beta),
                               start_gamma = initial_gamma,
                               K = K, S = S, J = J)

  # return gamma with rows in the order of control$sites
  gamma_out <- unname(mm_fit$gamma[match(control$sites, sites_ord), , drop = FALSE])
  rownames(gamma_out) <- control$sites

  est <- list(beta = mm_fit$beta,
              gamma = gamma_out,
              iterations = mm_fit$iterations)
  return(est)
}
