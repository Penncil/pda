require(data.table)
require(pda)
require(glmnet)
data(ADAP_data) # load simulated dataset

## In the toy example below we aim to analyze the association of a binary outcome 'status'
## with 49 covariates 'x1' to 'x49'  using logistic lasso regression.
## In this toy example, we have 3 sites: 'site1', 'site2', 'site3' and each has 300 subjects.
## We demonstrate using PDA ADAP can obtain a surrogate estimator that is close to the pooled estimate.
## We run the example in local directory.
## In actual collaboration, the data communication can be done via the PDA_OTA platform https://pda-ota.pdamethods.org/
## Each site can access via web browser to transfer aggregate data and check the progress of the project.


ADAP_data <- data.frame(sites=ADAP_data$sites, status=ADAP_data$y, x=ADAP_data$x)
colnames(ADAP_data) <- c("sites", "status", paste0("x", 1:49))

## set seed so that the CV folds (ADAP lead site) and the pooled fit are reproducible
set.seed(1)

## fit logistic reg using pooled data
fit.pool <- cv.glmnet(as.matrix(ADAP_data[,-c(1:2)]), ADAP_data$status, family = "binomial")
beta.pool <- as.matrix(coef(fit.pool, s = "lambda.min"))


sites <- as.character(unique(ADAP_data$sites))


# ############################  STEP 1: initialize  ###############################
control <- list(project_name = 'ADAP example',
                step = 'initialize',
                sites = sites,
                heterogeneity = FALSE,
                model = 'ADAP',
                family = 'lasso',
                outcome = "status",
                variables = colnames(ADAP_data)[-c(1,2)],
                optim_maxit = 100, # not used
                lead_site = 'site1',
                upload_date = as.character(Sys.time()) )


## run the example in local directory:
## specify your working directory, default is the tempdir
mydir <- getwd()  # tempdir()
## assume lead site1: the control file is transferred
pda(site_id = 'site1', control = control, dir = mydir, upload_without_confirm = T)


## assume remote site3: its local estimate is transferred
pda(site_id = 'site3', ipdata = ADAP_data[ADAP_data$sites == 'site3', -1], dir=mydir, upload_without_confirm = T)

## assume remote site2: its local estimate is transferred
pda(site_id = 'site2', ipdata = ADAP_data[ADAP_data$sites == 'site2', -1], dir=mydir, upload_without_confirm = T)

## assume lead site1: its local estimate is transferred
## control.json is also automatically updated
pda(site_id = 'site1', ipdata = ADAP_data[ADAP_data$sites == 'site1', -1], dir=mydir, upload_without_confirm = T)

## if lead site1 initialized before other sites,
## lead site1: uncomment to sync the control before STEP 2
# pda(site_id = 'site1', control = control)
# config <- getCloudConfig(site_id = 'site1')
# pdaSync(config)

# ############################  STEP 2: derivative  ###############################
## assume remote site3: its derivatives are transferred
pda(site_id = 'site3', ipdata = ADAP_data[ADAP_data$sites == 'site3', -1], dir=mydir, upload_without_confirm = T)

## assume remote site2: its derivatives are transferred
pda(site_id = 'site2', ipdata = ADAP_data[ADAP_data$sites == 'site2', -1], dir=mydir, upload_without_confirm = T)

## assume lead site1: its derivatives are transferred
pda(site_id = 'site1', ipdata = ADAP_data[ADAP_data$sites == 'site1', -1], dir=mydir, upload_without_confirm = T)

# ############################  STEP 3: estimate  ###############################
## assume lead site1: the surrogate estimate is transferred
pda(site_id = 'site1', ipdata = ADAP_data[ADAP_data$sites == 'site1', -1], dir=mydir, upload_without_confirm = T)

## the PDA ADAP is now completed!

## compare the surrogate estimate with the pooled estimate
config <- getCloudConfig(site_id = 'site1', dir=mydir)
fit.adap <- pdaGet(name = 'site1_estimate', config = config)
cbind(b.pool=c(beta.pool), b.adap=fit.adap$btilde)
## selected lambda and ridge gamma from the lead site
c(lambda=fit.adap$lambda, gamma=fit.adap$gamma)

