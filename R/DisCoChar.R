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
 

DisCoChar.steps <- c("initialize", "estimate")
DisCoChar.family <- "summary"


# Federated Characterization
# 3 types of variables: 
# - continuous (mean, s.d., median, min, max)
# - categorical (proportions)
# - survival (K-M, log-rank test, median time-to-event)

#' @useDynLib pda
#' @title PDA DisCoChar initialize
#' 
#' @usage DisCoChar.initialize(ipdata,control,config)
#' @param ipdata individual participant data
#' @param control pda control data
#' @param config local site configuration
#' 
#' @return init
#' @keywords internal
DisCoChar.initialize <- function(ipdata, control, config) {
  continuous_variables <- Characterization.get_variables(control, "cont")
  categorical_variables <- Characterization.get_variables(control, "cate")
  grouped_data <- Characterization.get_grouped_data(ipdata, control)
  N = nrow(ipdata)
  
  # Continuous variable local summary
  local_summary <- Characterization.rbind(
    lapply(grouped_data, function(gdat) {
      Characterization.rbind(
        lapply(continuous_variables, function(var_name) {
          dat <- gdat$data
          x <- dat[[var_name]]
          total_n = length(x)
          out <- data.frame(
            variable = var_name,
            group = gdat$group_level, #
            n_group = total_n, # length(x),
            missing_n = sum(is.na(x)),
            missing_percent = 100 * sum(is.na(x)) / total_n, # length(x),
            mean = mean(x, na.rm = TRUE),
            sd = sd(x, na.rm = TRUE),
            median = median(x, na.rm = TRUE),
            min = min(x, na.rm = TRUE),
            max = max(x, na.rm = TRUE),
            stringsAsFactors = FALSE
          ) 
          
          return(out)
        })
      )
    })
  )
  local_summary = local_summary %>% 
    mutate(variable = factor(variable, levels = continuous_variables))%>% 
      arrange(variable, group)
  
  # Categorical variable local summary
  local_categorical_summary <- Characterization.rbind(
    lapply(grouped_data, function(gdat) {
      Characterization.rbind(
        lapply(categorical_variables, function(var_name) {
          dat <- gdat$data
          x_original <- dat[[var_name]]
          total_n <- length(x_original)  
          x <- factor(x_original, levels = control$variables_lev[[var_name]]) 
          tab <- table(x, useNA = "ifany")
          
          out <- data.frame( 
            variable = var_name,
            group = gdat$group_level, #
            n_group = total_n,
            level = names(tab), 
            count = as.numeric(tab),
            percent = as.numeric(tab) / total_n * 100,  
            stringsAsFactors = FALSE
          ) 
          
          return(out)
        })
      )
    })
  )
  local_categorical_summary = local_categorical_summary %>% 
    mutate(variable = factor(variable, levels = categorical_variables))%>% 
      arrange(variable, group)
  
  # Survival variable local summary
  local_survival <- Characterization.initialize_survival(
    control = control,
    config = config,
    grouped_data = grouped_data
  )
  
  init <- list(
    site = config$site_id,
    site_size = N,
    group_by = control$group_by,
    # output as list for better presentation in json file
    continuous_summary = as.list(local_summary),
    categorical_summary = as.list(local_categorical_summary),
    survival_risk_tables = lapply(local_survival$risk_tables, as.list)
  )
  
  return(init)
}


#' @useDynLib pda
#' @title PDA DisCoChar estimation
#' 
#' @usage DisCoChar.estimate(ipdata, control,config)
#' @param ipdata no need
#' @param control PDA control
#' @param config cloud configuration
#' 
#' @details 3 types of variables: 
# - continuous (mean, s.d., median, min, max)
# - categorical (proportions)
# - survival (K-M, log-rank test, median time-to-event)
#' @return  list(continuous_summary, categorical_summary, survival_summary) 
#' @keywords internal
DisCoChar.estimate <- function(ipdata=NULL, control, config) {
  continuous_variables <- Characterization.get_variables(control, "cont")
  categorical_variables <- Characterization.get_variables(control, "cate")
  
  all_site_summaries <- Characterization.rbind(
    lapply(control$sites, function(site_i) {
      summary_i <- pdaGet(paste0(site_i, "_initialize"), config)
      as.data.frame(summary_i$continuous_summary)
    })
  )
  
  all_site_categorical_summaries <- Characterization.rbind(
    lapply(control$sites, function(site_i) {
      summary_i <- pdaGet(paste0(site_i, "_initialize"), config)
      as.data.frame(summary_i$categorical_summary)
    })
  )
  
  # Continuous estimate 
  cont_sum_group = data.table(all_site_summaries)[,.(n_group=sum(n_group, na.rm=T),
                                                        missing_n=sum(missing_n, na.rm=T),
                                                        missing_percent=sum(missing_n, na.rm=T)/sum(n_group, na.rm=T)*100,
                                                        mean = fed_mean(n_group-missing_n, mean),
                                                        sd = fed_sd(n_group-missing_n, mean, sd^2),
                                                        median=fed_median(n_group-missing_n, mean, median),
                                                        min=fed_min(min),
                                                        max=fed_max(max)),by=.(variable, group)] 
  cont_sum_total = data.table(all_site_summaries)[,.(n_group=sum(n_group, na.rm=T),
                                                        missing_n=sum(missing_n, na.rm=T),
                                                        missing_percent=sum(missing_n, na.rm=T)/sum(n_group, na.rm=T)*100,
                                                        mean = fed_mean(n_group-missing_n, mean),
                                                        sd = fed_sd(n_group-missing_n, mean, sd^2),
                                                        median=fed_median(n_group-missing_n, mean, median),
                                                        min=fed_min(min),
                                                        max=fed_max(max)),by=.(variable)]
  cont_sum_total = data.table(cont_sum_total$variable, group='Total', cont_sum_total[,-'variable'])
  federated_summary = rbind(cont_sum_group, cont_sum_total)
  
  # Categorical estimate 
  all_site_categorical_summaries = data.table(all_site_categorical_summaries)
  cate_sum_group = all_site_categorical_summaries[,.(n_group=sum(n_group, na.rm=T),
                                                                   count=sum(count, na.rm=T),
                                                                   percent=sum(count, na.rm=T)/sum(n_group, na.rm=T)*100 
                                                                   ),by=.(variable, group, level)] 
  cate_sum_total = all_site_categorical_summaries[,.(n_group=sum(n_group, na.rm=T),
                                                                    count=sum(count, na.rm=T),
                                                                    percent=sum(count, na.rm=T)/sum(n_group, na.rm=T)*100 
                                                                  ),by=.(variable, level)] 
  cate_sum_total = data.table(cate_sum_total$variable, group='Total', cate_sum_total[,-'variable'])
  federated_categorical_summary = rbind(cate_sum_group, cate_sum_total)
  
  # set some NA level n_group the same as others
  federated_categorical_summary[, n_group:=as.numeric(names(table(n_group))[which.max(table(n_group))]), by=group]
  federated_categorical_summary[is.na(level), percent:=count/n_group*100] 
  
  # Survival estimate: 
  # $risk_table: n_risk, n_event, n_censor 
  # $logrank: chi_sq, p_value
  # $median_time: Median_Time, Lower_CI, Upper_CI
  federated_survival <- Characterization.estimate_survival(
    control = control,
    config = config
  ) 
  
  return(list(
    continuous_summary = as.list(federated_summary),
    categorical_summary = as.list(federated_categorical_summary),
    survival_summary = federated_survival ))
}
