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

# Supporting code for ADAP (second-order, ridge-stabilized proximal-gradient
# solver). Functions in the first part are copied verbatim from ADAP/updated_functions.R
# (basic logistic functions, ADAP2.smooth, ADAP2.prox). ADAP2.localCV at the end
# is the summary-based version of ADAP2.prox.5CV used at the lead site in pda.

############################################################
## Ridge-stabilized proximal-gradient ADAP2
##
## Objective:
##
## L1(beta)
## + d^T beta
## + 1/2 (beta-betabar)^T A (beta-betabar)
## + gamma/2 ||beta[-1]-betabar[-1]||_2^2
## + lambda ||beta[-1]||_1
##
## where
## d = global gradient - local gradient at betabar
## A = global Hessian  - local Hessian at betabar
##
## The intercept beta[1] is neither lasso- nor ridge-penalized.
############################################################


############################################################
# Basic functions
############################################################

# numerically stable logistic negative log-likelihood
NLogLik.stable <- function(beta, X, Y){
  
  design <- cbind(1, X)
  eta <- as.vector(design %*% beta)
  
  log1pexp <- pmax(eta, 0) + log1p(exp(-abs(eta)))
  
  mean(log1pexp - as.numeric(Y) * eta)
}


# first-order gradient of logistic negative log-likelihood
Lgradient.stable <- function(beta, X, Y){
  
  design <- cbind(1, X)
  eta <- as.vector(design %*% beta)
  prob <- plogis(eta)
  
  as.numeric(
    crossprod(design, prob - as.numeric(Y)) / length(Y)
  )
}




# second-order gradient / Hessian
Lgradient2.stable <- function(beta, X){
  
  design <- cbind(1, X)
  eta <- as.vector(design %*% beta)
  prob <- plogis(eta)
  
  W <- prob * (1 - prob)
  
  crossprod(
    design,
    design * W
  ) / nrow(X)
}


# vectorized soft-thresholding
soft.vec <- function(x, thres){
  
  sign(x) * pmax(abs(x) - thres, 0)
}



############################################################
# Smooth part of stabilized ADAP2 objective
############################################################

ADAP2.smooth <- function(beta,
                         X,
                         Y,
                         betabar,
                         d,
                         A,
                         gamma){
  
  delta <- beta - betabar
  
  # ridge stabilization excludes intercept
  ridge <- 0.5 * gamma * sum(delta[-1]^2)
  
  NLogLik.stable(beta, X, Y) +
    sum(d * beta) +
    0.5 * as.numeric(
      crossprod(delta, A %*% delta)
    ) +
    ridge
}



############################################################
# Gradient of smooth part
############################################################

ADAP2.smooth.grad <- function(beta,
                              X,
                              Y,
                              betabar,
                              d,
                              A,
                              gamma){
  
  delta <- beta - betabar
  
  ridge.grad <- rep(0, length(beta))
  ridge.grad[-1] <- gamma * delta[-1]
  
  as.numeric(
    Lgradient.stable(beta, X, Y) +
      d +
      A %*% delta +
      ridge.grad
  )
}



############################################################
# Full objective
############################################################

ADAP2.objective <- function(beta,
                            X,
                            Y,
                            betabar,
                            d,
                            A,
                            lambda,
                            gamma){
  
  ADAP2.smooth(
    beta,
    X,
    Y,
    betabar,
    d,
    A,
    gamma
  ) +
    lambda * sum(abs(beta[-1]))
}



############################################################
# Proximal-gradient solver with backtracking
############################################################

ADAP2.prox <- function(X,
                       Y,
                       betabar,
                       L.all,
                       L2.all,
                       lambda,
                       gamma,
                       betainit = NULL,
                       step.init = 1,
                       backtrack = 0.5,
                       tol = 1e-5,
                       max.iter = 1000,
                       min.step = 1e-12,
                       verbose = FALSE){
  
  p <- ncol(X) + 1
  
  if (is.null(betainit)){
    betainit <- betabar
  }
  
  beta <- as.numeric(betainit)
  betabar <- as.numeric(betabar)
  L.all <- as.numeric(L.all)
  
  ##########################################################
  # ADAP2 correction
  ##########################################################
  
  H.all <- matrix(
    L2.all,
    nrow = p,
    ncol = p
  )
  
  # protect against numerical asymmetry
  H.all <- (H.all + t(H.all)) / 2
  
  L1.bar <- Lgradient.stable(
    betabar,
    X,
    Y
  )
  
  H1.bar <- Lgradient2.stable(
    betabar,
    X
  )
  
  d <- L.all - L1.bar
  
  A <- H.all - H1.bar
  A <- (A + t(A)) / 2
  
  
  ##########################################################
  # initialize
  ##########################################################
  
  obj.old <- ADAP2.objective(
    beta,
    X,
    Y,
    betabar,
    d,
    A,
    lambda,
    gamma
  )
  
  obj.history <- obj.old
  step.history <- numeric(0)
  
  message <- "Maximum iteration reached"
  converged <- FALSE
  
  
  ##########################################################
  # proximal-gradient iterations
  ##########################################################
  
  for (iter in seq_len(max.iter)){
    
    beta.old <- beta
    
    grad <- ADAP2.smooth.grad(
      beta.old,
      X,
      Y,
      betabar,
      d,
      A,
      gamma
    )
    
    g.old <- ADAP2.smooth(
      beta.old,
      X,
      Y,
      betabar,
      d,
      A,
      gamma
    )
    
    
    ########################################################
    # Backtracking
    ########################################################
    
    step <- step.init
    accepted <- FALSE
    
    
    repeat{
      
      # ordinary gradient step
      u <- beta.old - step * grad
      
      # proximal step
      beta.new <- u
      
      # intercept: no soft thresholding
      beta.new[1] <- u[1]
      
      # slopes: lasso proximal operator
      beta.new[-1] <- soft.vec(
        u[-1],
        step * lambda
      )
      
      
      delta.beta <- beta.new - beta.old
      
      
      # evaluate smooth objective
      g.new <- ADAP2.smooth(
        beta.new,
        X,
        Y,
        betabar,
        d,
        A,
        gamma
      )
      
      
      # standard proximal-gradient majorization condition
      upper.bound <-
        g.old +
        sum(grad * delta.beta) +
        sum(delta.beta^2) / (2 * step)
      
      
      if (is.finite(g.new) &&
          g.new <= upper.bound + 1e-12){
        
        accepted <- TRUE
        break
      }
      
      
      step <- step * backtrack
      
      
      if (step < min.step){
        break
      }
    }
    
    
    if (!accepted){
      
      message <- "Backtracking failed: step size too small"
      
      if (verbose){
        cat(message, "\n")
      }
      
      break
    }
    
    
    ########################################################
    # objective after accepted step
    ########################################################
    
    obj.new <- ADAP2.objective(
      beta.new,
      X,
      Y,
      betabar,
      d,
      A,
      lambda,
      gamma
    )
    
    
    obj.history <- c(
      obj.history,
      obj.new
    )
    
    step.history <- c(
      step.history,
      step
    )
    
    
    ########################################################
    # convergence criterion
    ########################################################
    
    rel.change <-
      sqrt(sum((beta.new - beta.old)^2)) /
      max(
        1,
        sqrt(sum(beta.old^2))
      )
    
    
    if (verbose){
      
      cat(
        "Iteration =", iter,
        " objective =", signif(obj.new, 8),
        " step =", signif(step, 5),
        " relative change =", signif(rel.change, 5),
        "\n"
      )
    }
    
    
    beta <- beta.new
    
    
    if (rel.change < tol){
      
      converged <- TRUE
      message <- "Successful convergence"
      break
    }
  }
  
  
  list(
    beta = beta,
    message = message,
    converged = converged,
    iteration = iter,
    objective = obj.history,
    step = step.history,
    d = d,
    A = A
  )
}


############################################################
# ADAP2 at the lead site (pda version)
#
# Same procedure as ADAP2.prox.5CV, but the global gradient and Hessian come
# from the site summaries (L.all, L2.all at betabar, weighted by site size)
# instead of the raw data at all sites. Only the lead site's data are used
# for the local 5-fold CV and the final fit.
#
# Inputs:
#   Xlocal    : lead site covariates, n x (p-1), intercept NOT included
#   Ylocal    : lead site 0/1 outcome
#   betabar   : expansion point (length p, intercept first)
#   L.all     : global gradient at betabar (site-size weighted mean)
#   L2.all    : global Hessian at betabar, as a vector of length p*p
#   N         : total sample size over all sites
############################################################

ADAP2.localCV <- function(Xlocal, Ylocal, betabar, L.all, L2.all, N,
                          gamma = NULL,
                          eps.ridge = 1e-6,
                          nlambda = 100,
                          lambda.min.ratio = NULL,
                          nfold = 5,
                          norder = NULL,
                          step.init = 1,
                          backtrack = 0.5,
                          tol = 1e-5,
                          max.iter = 1000,
                          verbose = FALSE){

  n <- nrow(Xlocal)
  p <- ncol(Xlocal) + 1
  betabar <- as.numeric(betabar)
  L.all <- as.numeric(L.all)

  # global and local Hessian at betabar
  H.all <- matrix(L2.all, nrow = p, ncol = p)
  H.all <- (H.all + t(H.all)) / 2
  H1.bar <- Lgradient2.stable(betabar, Xlocal)
  A.full <- H.all - H1.bar
  A.full <- (A.full + t(A.full)) / 2

  # one ridge parameter for all folds: the intercept is not ridge stabilized
  if (is.null(gamma)){
    A.slope <- A.full[-1, -1, drop = FALSE]
    eig.min <- min(eigen(A.slope, symmetric = TRUE, only.values = TRUE)$values)
    gamma <- max(0, eps.ridge - eig.min)
  }

  # lambda sequence from the gradient at zero slopes
  d.full <- L.all - Lgradient.stable(betabar, Xlocal, Ylocal)
  beta.zero <- rep(0, p)
  beta.zero[1] <- betabar[1]
  grad.zero <- ADAP2.smooth.grad(beta.zero, Xlocal, Ylocal, betabar, d.full, A.full, gamma)
  lam.max <- max(abs(grad.zero[-1]))
  if (is.null(lambda.min.ratio)){
    lambda.min.ratio <- ifelse(n < p, 0.02, 1e-4)
  }
  lam.seq <- exp(seq(log(lam.max), log(lambda.min.ratio * lam.max), length.out = nlambda))

  # local 5-fold CV
  if (is.null(norder)){
    norder <- sample(seq_len(n), n)
  }
  if (length(norder) != n){
    stop("norder must have length equal to local sample size.")
  }
  lam.path <- matrix(NA, nrow = nlambda, ncol = nfold)
  ndel.base <- round(n / nfold)
  for (f in seq_len(nfold)){
    iddel <- if (f != nfold) norder[(1 + ndel.base * (f - 1)):(ndel.base * f)] else
             norder[(1 + ndel.base * (f - 1)):n]
    ndel <- length(iddel)

    Xf <- Xlocal[-iddel, , drop = FALSE]
    Yf <- Ylocal[-iddel]
    Xfdel <- Xlocal[iddel, , drop = FALSE]
    Yfdel <- Ylocal[iddel]

    # remove the validation fold from the global gradient and Hessian
    L.validation <- Lgradient.stable(betabar, Xfdel, Yfdel)
    L.all.f <- (L.all * N - L.validation * ndel) / (N - ndel)
    L2.validation <- as.vector(Lgradient2.stable(betabar, Xfdel))
    L2.all.f <- (L2.all * N - L2.validation * ndel) / (N - ndel)

    # warm start from larger to smaller lambda
    betainit <- betabar
    for (la in seq_along(lam.seq)){
      fit.f <- ADAP2.prox(X = Xf, Y = Yf, betabar = betabar,
                          L.all = L.all.f, L2.all = L2.all.f,
                          lambda = lam.seq[la], gamma = gamma,
                          betainit = betainit, step.init = step.init,
                          backtrack = backtrack, tol = tol,
                          max.iter = max.iter, verbose = FALSE)
      if (fit.f$converged){
        beta.new <- fit.f$beta
        lam.path[la, f] <- NLogLik.stable(beta.new, Xfdel, Yfdel)
        betainit <- beta.new
      } else if (verbose){
        cat("Fold", f, "lambda index", la, "did not converge:", fit.f$message, "\n")
      }
    }
  }

  # select lambda: only lambdas converged in all folds are eligible
  n.valid <- rowSums(!is.na(lam.path))
  cv.error <- rowMeans(lam.path, na.rm = TRUE)
  cv.error[n.valid < nfold] <- Inf
  if (all(!is.finite(cv.error))){
    stop("No lambda successfully converged in all CV folds.")
  }
  lambda.est <- lam.seq[which.min(cv.error)]

  # final fit on the full local data with the selected lambda and the same gamma
  fit.final <- ADAP2.prox(X = Xlocal, Y = Ylocal, betabar = betabar,
                          L.all = L.all, L2.all = L2.all,
                          lambda = lambda.est, gamma = gamma,
                          betainit = betabar, step.init = step.init,
                          backtrack = backtrack, tol = tol,
                          max.iter = max.iter, verbose = verbose)
  if (!fit.final$converged){
    warning(paste("ADAP2 final fit did not converge:", fit.final$message))
  }

  list(beta = fit.final$beta,
       lambda = lambda.est,
       gamma = gamma,
       lambda.seq = lam.seq,
       cv.error = cv.error,
       converged = fit.final$converged,
       norder = norder)
}
