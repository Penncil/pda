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


# https://style.tidyverse.org/functions.html#naming
# https://ohdsi.github.io/Hades/codeStyle.html#OHDSI_code_style_for_R

# set in pda() ?
#********* remove "synthesize" ***************#
ADAP.steps <- c('initialize','derive','estimate')
ADAP.family <- 'lasso'

#' @useDynLib pda
#' @title ADAP initialize
#' 
#' @usage ADAP.initialize(ipdata,control,config)
#' @param ipdata individual participant data
#' @param control pda control data
#' @param config local site configuration
#' 
#' @return init
#' @keywords internal
ADAP.initialize <- function(ipdata,control,config){
  #****** ipdata columns: outcome, intercept, covariates
  fit0 <- glmnet::cv.glmnet(as.matrix(ipdata[,-c(1:2)]), ipdata$status, family = "binomial")
  beta_i <- as.numeric(coef(fit0, s = "lambda.min"))
  
  #ipdata include intercept, so use 0 + . in glm
  #fit_i <- glm(status ~ 0+., data=ipdata,family = "binomial"(link = "logit"))
  init <- list(site = config$site_id,
               site_size = nrow(ipdata),
               bhat_i = beta_i, #fit_i$coef,
               #**************** changed *********************#
               #use rep to avoid problem in pdasync in line524
               Vhat_i = rep(nrow(ipdata),length(beta_i)))
  return(init)
}

#' @useDynLib pda
#' @title ADAP derivatives
#' 
#' @usage ADAP.derive(ipdata,control,config)
#' @param ipdata individual participant data
#' @param control pda control data
#' @param config local site configuration
#'
#' @return  list(site=config$site_id, site_size = nrow(ipdata), logL_D1=logL_D1, logL_D2=logL_D2)
#' @keywords internal
ADAP.derive <- function(ipdata,control,config){
  # data sanity check ...
  px <- ncol(ipdata) - 1  # X includes intercept
  # get b_meta as initial bbar
  bhat <- rep(0, px)
  vbhat <- rep(0, px)  # sample size to be used as weights in ADAP  
  #******** control$sites contains all sites
  for(site_i in control$sites){
    init_i <- pdaGet(paste0(site_i,'_initialize'),config)
    bhat = rbind(bhat, init_i$bhat_i)
    vbhat = rbind(vbhat, init_i$Vhat_i)
  }
  bhat = bhat[-1,]
  vbhat = vbhat[-1,]
  
  # #estimate from meta-analysis
  # betameta = apply(bhat/vbhat,2,function(x){sum(x, na.rm = T)})/apply(1/vbhat,2,function(x){sum(x, na.rm = T)})
  # vmeta = 1/apply(1/vbhat,2,function(x){sum(x, na.rm = T)})
  
  # initialize with the weighted average 
  betameta <- apply(diag(vbhat[,1]/sum(vbhat[,1]))%*%bhat, 2, sum, na.rm = TRUE)
  bbar <- betameta 
  
  # 1st and 2nd derivatives
  status <- ipdata$status
  X <- as.matrix(ipdata[,-1])
  
  expit = function(x){1/(1+exp(-x))}
  
  #******** Rui: logL, ADAP: -logL as objective function
  #first order gradient
  Lgradient = function(beta,X,Y){
    design = X  # cbind(1,X)
    -t(Y-expit(design%*%t(t(beta))))%*%design/length(Y)
  }
  
  #second-order gradient
  Lgradient2 = function(beta,X){
    design = X # cbind(1,X)
    Z=expit(design%*%beta)
    t(c(Z*(1-Z))*design)%*%design/nrow(X)
  }
  
  logL_D1 <- Lgradient(bbar,X,ipdata$status)
  logL_D2 <- Lgradient2(bbar,X)
  
  derivatives <- list(
    site=config$site_id, 
    site_size = nrow(ipdata),
    logL_D1=logL_D1,
    logL_D2=logL_D2)  # , bbar=bbar, bhat=bhat
  
  return(derivatives)
}


#' @useDynLib pda
#' @title ADAP surrogate estimation
#' 
#' @usage ADAP.estimate(ipdata,control,config)
#' @param ipdata local data in data frame
#' @param control PDA control
#' @param config cloud configuration
#' 
#' @details step-3: second-order surrogate (ADAP2) at the lead site: ridge-stabilized proximal-gradient lasso, lambda chosen by local 5-fold CV
#' @return  list(btilde, lambda, gamma, site, site_size): btilde is the ADAP2 surrogate estimate, lambda the CV-selected penalty, gamma the ridge stabilization
#' @keywords internal
ADAP.estimate <- function(ipdata,control,config) {
  # ipdata columns: status, intercept, covariates (intercept added by pda())
  Ylocal <- as.numeric(ipdata$status)
  Xlocal <- as.matrix(ipdata[,-c(1,2)])   # covariates; ADAP2 adds the intercept
  n <- nrow(Xlocal)
  p <- ncol(Xlocal) + 1

  # global gradient and Hessian at betabar from the site summaries
  # (site-size weighted means of the per-site derivatives from ADAP.derive)
  N <- 0
  S1 <- rep(0, p)
  S2 <- matrix(0, p, p)
  for(site_i in control$sites){
    derivatives_i <- pdaGet(paste0(site_i,'_derive'),config)
    S1 <- S1 + derivatives_i$logL_D1 * derivatives_i$site_size
    S2 <- S2 + derivatives_i$logL_D2 * derivatives_i$site_size
    N <- N + derivatives_i$site_size
  }
  L.all  <- S1 / N
  L2.all <- as.vector(S2 / N)

  # expansion point: the sample-size weighted average estimator from initialize
  betabar <- c(control$beta_init)

  fit <- ADAP2.localCV(Xlocal = Xlocal, Ylocal = Ylocal,
                       betabar = betabar, L.all = L.all, L2.all = L2.all, N = N)

  surr <- list(btilde = fit$beta,
               lambda = fit$lambda,
               gamma = fit$gamma,
               site = config$site_id,
               site_size = n)
  return(surr)
}
