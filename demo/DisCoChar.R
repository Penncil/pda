
setwd('Characterization/')
# "/Users/chongliang/Dropbox/PDA-git/Characterization"

## simu data
require(data.table)
# dat$time = round(dat$time, 1)
dat$age = round(rnorm(nrow(dat), 60,10), 1)
dat$sex = rbinom(nrow(dat), 1, 0.5)
dat$BMI = round(rnorm(nrow(dat), 30,3), 1)
dat$CCI = rpois(nrow(dat), 1)
dat$BMI[200:300] = NA
dat$CCI[800:900] = NA
dat$OStime = round(dat$OStime,1)
# dat$OSstatus = dat$status 
dat$PFStime = round(pmin(dat$PFStime, dat$OStime/runif(nrow(dat), 1.2, 2)), 1)
# table(dat$Site)
# dat$time[400:440] = NA
# dat$OSstatus[500:550] = NA

dat = data.table(dat)[,c('Site', 'Arm', 'age','BMI', 'sex','CCI', 'OStime', 'OSstatus', 'PFStime', 'PFSstatus')]
dat[Site=='Japan', Site:='site1']
dat[Site=='China', Site:='site2']
dat[Site%in%c('Taiwan', 'India'), Site:='site3']
dat[Arm=='ami+laz', Arm:='DrugX']
dat[Arm=='osi+chemo', Arm:='SoC']
cancer_drug = dat
# save(cancer_drug, file="/Users/chongliang/Dropbox/PDA-git/pda/data/cancer_drug.rda")
site_data <- split(dat, dat$site)

# control setup
control <- list()
control$model <- "DisCoChar"
control$sites <- names(site_data)
control$variables <- c('age','BMI', 'sex','CCI', "Surv(time, status)", "Surv(OStime, OSstatus)")
control$variables.type <- c("cont", "cont", "cate", "cate", "surv", "surv")
control$variables.level = list(sex=c(0,1), CCI=c(0:5))
control$group_by <- "Arm"
control$time_points <- seq(0, admin_tau, by = time_gap)
control

for (site_i in control$sites) {
  # config_i <- list(site_id = site_i)
  config_i = getCloudConfig(site_id=site_i, dir=getwd() )
  
  init_i <- DisCoChar.initialize(
    ipdata = site_data[[site_i]],
    control = control,
    config = config_i
  )
  pdaPut(init_i, paste0(site_i, "_initialize"), config_i, F, F,digits=4)
  # assign(paste0(site_i, "_initialize"), init_i, envir = .pda_store)
}

# tt = as.list(data.table(init_i$categorical_summary))
# pdaPut(tt, paste0( "test"), config_i, F, F,digits=4)
# as.data.table(pdaGet('test',config_i))

config_i = getCloudConfig(site_id='site0', dir=getwd() )
fed = DisCoChar.estimate(control, config_i)
fed$continuous_summary  
fed$categorical_summary
fed$survival_summary$`Surv(time, status)` 
 

