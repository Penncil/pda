require(data.table)
# require(pda)

## ODMM: one-shot distributed majorization-minimization algorithm for
## federated clustering via latent class model
## (Wang, Hu, Dai, Carroll and Chen, On MM Algorithms for Decentralized Data).
## Toy example: 3 sites, 1000 individuals each, J = 3 binary items (I1, I2, I3),
## S = 2 latent classes. Class-specific item probabilities beta are common across
## sites; class proportions gamma are site-specific.
## The lead site (site1) runs the final MM estimation; the other sites send
## summary-level gradients and Hessians only.

data(ODMM_data)
ODMM_data$site <- as.character(ODMM_data$site)
sites <- paste0('site', 1:3)
data_split <- split(ODMM_data[, c('I1','I2','I3')], ODMM_data$site)

# ############################  control  ###############################
# common starting values for beta (S x J) and gamma (K x S)
J <- 3; S <- 2; K <- length(sites)
set.seed(2026)
g <- runif(K, 0.2, 0.8)
initial_gamma <- cbind(g, 1 - g)
initial_beta  <- matrix(runif(S * J, 0.2, 0.8), S, J)

control <- list(project_name = 'ODMM toy example',
                step = 'initialize',
                sites = sites,
                lead_site = 'site1',
                model = 'ODMM',
                variables = c('I1','I2','I3'),   # binary item columns
                S = S,                           # number of latent classes
                initial_beta = initial_beta,
                initial_gamma = initial_gamma,
                upload_date = as.character(Sys.time()) )

## run the example in local directory:
## specify your working directory, default is the tempdir
mydir <- getwd()   # tempdir()
file.remove(list.files(mydir,full.names = T)[grepl('.json', list.files(mydir))])

# ############################  STEP 1: initialize  ###############################
# the lead site writes the control file first
pda(site_id = 'site1', control = control, dir = mydir, upload_without_confirm = T, silent_message = F)

# every site runs local EM; the lead site runs last so that the average of the
# site betas (ave_beta) is computed once all sites have reported
pda(site_id = 'site3', ipdata = data_split[[3]], dir = mydir, upload_without_confirm = T)
pda(site_id = 'site2', ipdata = data_split[[2]], dir = mydir, upload_without_confirm = T)
pda(site_id = 'site1', ipdata = data_split[[1]], dir = mydir, upload_without_confirm = T)

# ############################  STEP 2: derive  ###############################
# collaborating sites refresh gamma with beta fixed at ave_beta, and send the
# gradient and Hessian of their local log-likelihood to the lead site
pda(site_id = 'site3', ipdata = data_split[[3]], dir = mydir, upload_without_confirm = T)
pda(site_id = 'site2', ipdata = data_split[[2]], dir = mydir, upload_without_confirm = T)
pda(site_id = 'site1', ipdata = data_split[[1]], dir = mydir, upload_without_confirm = T)

# ############################  STEP 3: estimate  ###############################
# the lead site runs the MM iteration and outputs beta (S x J) and gamma (K x S)
pda(site_id = 'site1', ipdata = data_split[[1]], dir = mydir, upload_without_confirm = T)

config <- getCloudConfig(site_id = control$lead_site, dir = mydir)
fit.pda <- pdaGet(name = 'site1_estimate', config = config)
fit.pda$beta
fit.pda$gamma

# ############################  pooled clustering comparison  ###############################
# Benchmark (not a pda method): EM on the pooled individual-level data from all
# sites, started from the same initial values. pda:::  accesses the internal
# ODMM helpers that are not exported.
obs_list <- lapply(sites, function(s) as.matrix(data_split[[s]]))
names(obs_list) <- sites
pool.fit <- pda:::odmm_pool_EM(obs_list, initial_beta = initial_beta, initial_gamma = initial_gamma)

beta.odmm  <- pda:::odmm_as_matrix(fit.pda$beta)
gamma.odmm <- pda:::odmm_as_matrix(fit.pda$gamma)

beta.diff  <- max(abs(beta.odmm - pool.fit$beta))     # 9.09e-05
gamma.diff <- max(abs(gamma.odmm - pool.fit$gamma))    # 1.26e-04

# posterior class assignment of each individual, ODMM vs pooled EM
cls.odmm <- lapply(seq_along(sites), function(k)
  max.col(pda:::odmm_compute_cond_exp(beta.odmm, gamma.odmm[k, ], obs_list[[k]], S, J)))
cls.pool <- lapply(seq_along(sites), function(k)
  max.col(pda:::odmm_compute_cond_exp(pool.fit$beta, pool.fit$gamma[k, ], obs_list[[k]], S, J)))
agree <- sapply(seq_along(sites), function(k) mean(cls.odmm[[k]] == cls.pool[[k]]))
# class assignment is identical to pooled EM for every individual (agreement = 1 at site1, site2, site3)
