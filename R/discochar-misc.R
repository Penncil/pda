# ============================================================
# characterization.R
# Federated cohort-level summary statistics
# Continuous + categorical + survival variables
# Optional group-by arm feature
# With missingness reporting
# ============================================================

# Example control input:
# control$variables <- c("age", "sex", "Surv(time, status)")
# control$variables_type <- c("cont", "cate", "surv")
# control$model <- "Characterization"
# control$group_by <- "Arm"   # optional
# control$time_points <- c(1, 3, 6, 9, 12)

Characterization.steps <- c("initialize", "estimate")
Characterization.family <- "summary"


# ============================================================
# Helper: get variables by user-specified type
# ============================================================

Characterization.get_variables <- function(control, type) {
  control$variables[control$variables_type == type]
}


Characterization.rbind <- function(x) {
  x <- x[!sapply(x, is.null)]
  if (length(x) == 0) return(data.frame())
  do.call(rbind, x)
}


# ============================================================
# Helper: create grouped data list
# ============================================================

Characterization.get_grouped_data <- function(ipdata, control) {
  
  if (is.null(control$group_by)) {
    return(list(
      list(
        group_by = NA_character_,
        group_level = NA_character_,
        data = ipdata
      )
    ))
  }
  
  group_by <- control$group_by
  
  group_levels <- sort(unique(as.character(ipdata[[group_by]][!is.na(ipdata[[group_by]])])))
  
  grouped_data <- lapply(group_levels, function(g) {
    
    list(
      group_by = group_by,
      group_level = g,
      data = ipdata[
        !is.na(ipdata[[group_by]]) &
          as.character(ipdata[[group_by]]) == g,
        ,
        drop = FALSE
      ]
    )
  })
  
  return(grouped_data)
}


Characterization.add_group_columns <- function(df, group_by, group_level, control) {
  
  if (!is.null(control$group_by)) {
    df <- cbind(
      group_by = group_by,
      group_level = group_level,
      df
    )
  }
  
  return(df)
}


# ============================================================
# Helper: parse Surv(time, status)
# ============================================================

Characterization.parse_surv <- function(surv_str) {
  
  inner <- gsub("^Surv\\(|\\)$", "", trimws(surv_str))
  parts <- trimws(strsplit(inner, ",")[[1]])
  
  if (length(parts) != 2) {
    stop("Survival variables must be specified as Surv(time, status).")
  }
  
  list(
    time = parts[1],
    status = parts[2]
  )
}


# ============================================================
# Helper: get survival outcomes
# ============================================================

Characterization.get_survival_outcomes <- function(control) {
  
  survival_variables <- Characterization.get_variables(control, "surv")
  
  if (length(survival_variables) == 0) {
    return(data.frame(
      outcome = character(),
      surv = character(),
      stringsAsFactors = FALSE
    ))
  }
  
  variable_names <- names(survival_variables)
  
  if (is.null(variable_names)) {
    outcome_names <- as.character(survival_variables)
  } else {
    outcome_names <- ifelse(
      is.na(variable_names) | variable_names == "",
      as.character(survival_variables),
      variable_names
    )
  }
  
  data.frame(
    outcome = outcome_names,
    surv = as.character(survival_variables),
    stringsAsFactors = FALSE
  )
}


# ============================================================
# Helper: get time points
# ============================================================

Characterization.get_time_points <- function(control) {
  
  if (is.null(control$time_points)) {
    stop("For survival variables, provide control$time_points.")
  }
  
  if (!is.numeric(control$time_points)) {
    stop("control$time_points must be a numeric vector.")
  }
  
  if (length(control$time_points) == 0) {
    stop("control$time_points cannot be empty.")
  }
  
  sort(unique(control$time_points))
}


# ============================================================
# Helper: survival plot
# ============================================================

Characterization.survival_plot <- function(ci_data, outcome, time_points) {
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
      !requireNamespace("scales", quietly = TRUE)) {
    warning("ggplot2 and scales are required for survival plots. Returning NULL.")
    return(NULL)
  }
  
  ggplot2::ggplot(
    ci_data,
    ggplot2::aes(
      x = time,
      y = cum_surv,
      color = group,
      fill = group
    )
  ) +
    ggplot2::geom_step(linewidth = 1.1) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower_95, ymax = upper_95),
      alpha = 0.15,
      linetype = 0
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      labels = scales::percent
    ) +
    ggplot2::scale_x_continuous(
      limits = range(time_points),
      breaks = time_points
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::labs(
      y = "Survival Probability",
      x = "Time",
      title = sprintf("Federated KM — %s", outcome)
    ) +
    ggplot2::theme(
      legend.position = c(0.75, 0.85),
      legend.background = ggplot2::element_rect(
        fill = scales::alpha("white", 0.5)
      ),
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 11),
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5,
        size = 18
      ),
      panel.grid.minor = ggplot2::element_blank()
    )
}


# ============================================================
# Helper: survival local summary
# ============================================================

Characterization.initialize_survival <- function(control, config, grouped_data) {
  
  survival_outcomes <- Characterization.get_survival_outcomes(control)
  
  if (nrow(survival_outcomes) == 0) {
    return(list(
      summary = data.frame(),
      risk_tables = list()
    ))
  }
  
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("The survival package is required for survival variables.")
  }
  
  time_points <- Characterization.get_time_points(control)
  
  risk_tables <- vector("list", nrow(survival_outcomes))
  names(risk_tables) <- survival_outcomes$outcome
  
  summary_list <- vector("list", nrow(survival_outcomes))
  
  for (i in seq_len(nrow(survival_outcomes))) {
    
    outcome <- survival_outcomes$outcome[i]
    cols <- Characterization.parse_surv(survival_outcomes$surv[i])
    time_col <- cols$time
    status_col <- cols$status
    
    risk_tables[[outcome]] <- Characterization.rbind(
      lapply(grouped_data, function(gdat) {
        
        dat <- gdat$data
        
        if (is.null(control$group_by)) {
          group_by_value <- "overall"
          group_level_value <- "single arm"
        } else {
          group_by_value <- gdat$group_by
          group_level_value <- gdat$group_level
        }
        
        df <- data.frame(
          # group_by = group_by_value,
          # group_level = group_level_value,
          group = group_level_value,
          time = as.numeric(dat[[time_col]]),
          status = as.numeric(dat[[status_col]]),
          stringsAsFactors = FALSE
        )
        
        df_complete <- df[!is.na(df$time) & !is.na(df$status), , drop = FALSE]
        
        if (nrow(df_complete) == 0) {
          return(data.frame(
            # site = config$site_id,
            # variable = outcome,
            # group_by = group_by_value,
            # group_level = group_level_value,
            group = group_level_value,
            time = time_points,
            n.risk = 0,
            n.event = 0,
            n.censor = 0,
            stringsAsFactors = FALSE
          ))
        }
        
        fit <- survival::survfit(
          survival::Surv(time, status) ~ 1,
          data = df_complete
        )
        
        s <- summary(fit, times = time_points, extend = TRUE)
        
        data.frame(
          # site = config$site_id,
          # variable = outcome,
          # group_by = group_by_value,
          # group_level = group_level_value,
          group = group_level_value,
          time = s$time,
          n.risk = s$n.risk + s$n.event + s$n.censor,
          n.event = s$n.event,
          n.censor = s$n.censor,
          stringsAsFactors = FALSE
        )
      })
    )
    
    summary_list[[i]] <- Characterization.rbind(
      lapply(grouped_data, function(gdat) {
        
        dat <- gdat$data
        
        if (is.null(control$group_by)) {
          group_by_value <- "overall"
          group_level_value <- "single arm"
        } else {
          group_by_value <- gdat$group_by
          group_level_value <- gdat$group_level
        }
        
        total_n <- nrow(dat)
        n_nonmissing <- sum(!is.na(dat[[time_col]]) & !is.na(dat[[status_col]]))
        missing_n <- total_n - n_nonmissing
        
        if (total_n == 0) {
          missing_percent <- NA_real_
        } else {
          missing_percent <- 100 * missing_n / total_n
        }
        
        data.frame(
          # site = config$site_id,
          # variable = outcome,
          # group_by = group_by_value,
          # group_level = group_level_value,
          group = group_level_value,
          # total_n = total_n,
          n_group = total_n,
          # n = n_nonmissing,
          missing_n = missing_n,
          missing_percent = missing_percent,
          # time_col = time_col,
          # status_col = status_col,
          stringsAsFactors = FALSE
        )
      })
    )
  }
  
  list(
    summary = Characterization.rbind(summary_list),
    risk_tables = risk_tables
  )
}


# Characterization.initialize() in FedCharacterization.R

# ============================================================
# 2. Federated mean
# ============================================================

fed_mean <- function(n, mu) {
  
  total_n <- sum(n, na.rm = TRUE)
  
  if (total_n == 0) {
    return(NA_real_)
  }
  
  mu_c <- sum(n * mu, na.rm = TRUE) / total_n
  
  return(mu_c)
}


# ============================================================
# 3. Federated variance
# ============================================================

fed_variance <- function(n, mu, v) {
  
  total_n <- sum(n, na.rm = TRUE)
  
  if (total_n <= 1) {
    return(NA_real_)
  }
  
  mu_c <- fed_mean(n, mu)
  
  within_site_ss <- sum((n - 1) * v, na.rm = TRUE)
  between_site_ss <- sum(n * (mu - mu_c)^2, na.rm = TRUE)
  
  pooled_variance <- (within_site_ss + between_site_ss) / (total_n - 1)
  
  return(pooled_variance)
}


# ============================================================
# 4. Federated standard deviation
# ============================================================

fed_sd <- function(n, mu, v) {
  
  pooled_variance <- fed_variance(n, mu, v)
  
  pooled_sd <- sqrt(pooled_variance)
  
  return(pooled_sd)
}


# ============================================================
# 5. Federated minimum
# ============================================================

fed_min <- function(v_min) {
  
  global_min <- min(v_min, na.rm = TRUE)
  
  if (is.infinite(global_min)) {
    return(NA_real_)
  }
  
  return(global_min)
}


# ============================================================
# 6. Federated maximum
# ============================================================

fed_max <- function(v_max) {
  
  global_max <- max(v_max, na.rm = TRUE)
  
  if (is.infinite(global_max)) {
    return(NA_real_)
  }
  
  return(global_max)
}


# ============================================================
# 7. Federated median
# ============================================================

fed_median <- function(n, mu, m) {
  
  total_n <- sum(n, na.rm = TRUE)
  
  mu_c <- sum(n * mu, na.rm = TRUE) / total_n # wt avg mean
  
  m_w <- sum(n * m, na.rm = TRUE) / total_n   # wt avg median
  
  tmp = abs(mu_c / m_w - 1)
  if (!is.na(tmp) & tmp > 0.3) {    # empirical cutoff: data heavily skewed 
    estimated_median <- m_w
  } else {
    estimated_median <- (1 / 3) * mu_c + (2 / 3) * m_w  # Pearson nudge
  }
  
  return(estimated_median)
}


# ============================================================
# 8. Convenient wrapper:
#    max, min, mean, median, variance, sd
# ============================================================

fed_max_min_mean_median_variance_sd <- function(n, mu, m, v_min, v_max, v) {
  
  total_n <- sum(n, na.rm = TRUE)
  
  pooled_mean <- fed_mean(
    n = n,
    mu = mu
  )
  
  pooled_variance <- fed_variance(
    n = n,
    mu = mu,
    v = v
  )
  
  pooled_sd <- fed_sd(
    n = n,
    mu = mu,
    v = v
  )
  
  estimated_median <- fed_median(
    n = n,
    mu = mu,
    m = m
  )
  
  global_min <- fed_min(
    v_min = v_min
  )
  
  global_max <- fed_max(
    v_max = v_max
  )
  
  median_min_max <- paste0(
    round(estimated_median, 4),
    " [",
    global_min,
    ", ",
    global_max,
    "]"
  )
  
  return(list(
    n = total_n,
    mean = pooled_mean,
    variance = pooled_variance,
    sd = pooled_sd,
    median = estimated_median,
    min = global_min,
    max = global_max,
    median_min_max = median_min_max
  ))
}


# ============================================================
# 9. Federated categorical counts
# ============================================================

fed_categorical_counts <- function(level, count) {
  
  tmp <- data.frame(
    level = as.character(level),
    count = as.numeric(count),
    stringsAsFactors = FALSE
  )
  
  tmp <- tmp[!is.na(tmp$level), ]
  
  if (nrow(tmp) == 0) {
    return(data.frame(
      level = character(),
      count = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  
  pooled_counts <- aggregate(
    count ~ level,
    data = tmp,
    FUN = sum,
    na.rm = TRUE
  )
  
  pooled_counts <- pooled_counts[order(pooled_counts$level), ]
  rownames(pooled_counts) <- NULL
  
  return(pooled_counts)
}


# ============================================================
# 10. Federated categorical proportion
# ============================================================

fed_proportion <- function(count) {
  
  total_n <- sum(count, na.rm = TRUE)
  
  if (total_n == 0) {
    return(rep(NA_real_, length(count)))
  }
  
  proportion <- count / total_n
  
  return(proportion)
}


# ============================================================
# 11. Federated categorical mode
# ============================================================

fed_mode <- function(level, count) {
  
  if (length(level) == 0 || length(count) == 0) {
    return(NA_character_)
  }
  
  total_n <- sum(count, na.rm = TRUE)
  
  if (total_n == 0) {
    return(NA_character_)
  }
  
  max_count <- max(count, na.rm = TRUE)
  
  mode_value <- level[count == max_count]
  
  mode_value <- paste(mode_value, collapse = "; ")
  
  return(mode_value)
}


# ============================================================
# 12. Convenient wrapper:
#     categorical mode and proportion
# ============================================================

fed_mode_proportion <- function(level, count) {
  
  pooled_counts <- fed_categorical_counts(
    level = level,
    count = count
  )
  
  if (nrow(pooled_counts) == 0) {
    return(data.frame(
      n = 0,
      level = NA_character_,
      count = 0,
      proportion = NA_real_,
      mode = NA_character_,
      stringsAsFactors = FALSE
    ))
  }
  
  total_n <- sum(pooled_counts$count, na.rm = TRUE)
  
  pooled_counts$proportion <- fed_proportion(
    count = pooled_counts$count
  )
  
  mode_value <- fed_mode(
    level = pooled_counts$level,
    count = pooled_counts$count
  )
  
  result <- data.frame(
    n = total_n,
    level = pooled_counts$level,
    count = pooled_counts$count,
    proportion = pooled_counts$proportion,
    mode = mode_value,
    stringsAsFactors = FALSE
  )
  
  return(result)
}


# ============================================================
# Helper: get group levels in estimate step
# ============================================================

Characterization.get_estimate_groups <- function(all_site_summaries, control) {
  
  if (is.null(control$group_by)) {
    return(NA_character_)
  }
  
  if (nrow(all_site_summaries) == 0) {
    return(character())
  }
  
  group_levels <- sort(unique(as.character(all_site_summaries$group)))
  
  return(group_levels)
}


# ============================================================
# Helper: survival median
# ============================================================

Characterization.find_median_intercept <- function(time_vec, surv_vec) {
  
  if (length(surv_vec) == 0 || all(is.na(surv_vec))) {
    return(NA_real_)
  }
  
  if (min(surv_vec, na.rm = TRUE) > 0.5) {
    return(NA_real_)
  }
  
  if (!any(surv_vec >= 0.5, na.rm = TRUE)) {
    return(min(time_vec[surv_vec < 0.5], na.rm = TRUE))
  }
  
  t_above <- max(time_vec[surv_vec >= 0.5], na.rm = TRUE)
  t_below <- min(time_vec[surv_vec < 0.5], na.rm = TRUE)
  
  if (!is.finite(t_above) || !is.finite(t_below)) {
    return(NA_real_)
  }
  
  s_above <- surv_vec[which(time_vec == t_above)[1]]
  s_below <- surv_vec[which(time_vec == t_below)[1]]
  
  if (is.na(s_above) || is.na(s_below) || s_above == s_below) {
    return(NA_real_)
  }
  
  median_time <- t_above +
    (t_below - t_above) * (s_above - 0.5) / (s_above - s_below)
  
  return(median_time)
}


# ============================================================
# Helper: survival estimate
# ============================================================

# [2026.5.18] fix the log rank test results
Characterization.estimate_survival <- function(control, config) { 
  survival_outcomes <- Characterization.get_survival_outcomes(control)
  if (nrow(survival_outcomes) == 0) {
    return(survival_summary = list() )
  }
  
  time_points <- Characterization.get_time_points(control)  
  survival_summary <- list()

  for (i in seq_len(nrow(survival_outcomes))) {
    outcome <- survival_outcomes$outcome[i]
    site_tables <- lapply(control$sites, function(site_i) {
      init_i <- pdaGet(paste0(site_i, "_initialize"), config)
      as.data.frame(init_i$survival_risk_tables[[outcome]])
    })
    
    all_risk_tables <- Characterization.rbind(site_tables)
    
    if (nrow(all_risk_tables) == 0) {
      next
    }
    
    agg_stats <- aggregate(
      cbind(n.risk, n.event, n.censor) ~ group + time,
      data = all_risk_tables,
      FUN = sum,
      na.rm = TRUE
    )
    
    names(agg_stats)[names(agg_stats) == "n.risk"] <- "total_n_risk"
    names(agg_stats)[names(agg_stats) == "n.event"] <- "total_n_event"
    names(agg_stats)[names(agg_stats) == "n.censor"] <- "total_n_censor"
    
    agg_stats <- agg_stats[order(agg_stats$group, agg_stats$time), ] # _level
    rownames(agg_stats) <- NULL
    
    agg_plot_data <- Characterization.rbind(
      lapply(split(agg_stats, agg_stats$group), function(tmp) { # _level
        denom <- tmp$total_n_risk - tmp$total_n_censor / 2
        tmp$p_survive <- ifelse(
          tmp$total_n_risk == 0 | denom == 0,
          0,
          1 - (tmp$total_n_event / denom)
        )
        
        tmp$cum_surv <- cumprod(tmp$p_survive)
        tmp
      })
    )
    
    group_levels <- sort(unique(agg_stats$group)) 
    # log-rank test
    if (!is.null(control$group_by) && length(group_levels) > 1) {
      # [2026.5.18] modified here
      logrank_detail <- agg_stats %>%
        dplyr::group_by(time) %>%
        dplyr::mutate(
          N_total = sum(total_n_risk, na.rm = TRUE),
          D_total = sum(total_n_event, na.rm = TRUE),
          expected_event = dplyr::if_else(
            N_total == 0,
            0,
            D_total * (total_n_risk / N_total)
          )
        ) %>%
        dplyr::group_by(group) %>%  
        dplyr::summarise(
          Observed = sum(total_n_event, na.rm = TRUE),
          Expected = sum(expected_event, na.rm = TRUE),
          .groups = "drop"
        )
      
      chi_sq_stat <- sum(
        ifelse(
          logrank_detail$Expected == 0,
          0,
          (logrank_detail$Observed - logrank_detail$Expected)^2 /
            logrank_detail$Expected
        ),
        na.rm = TRUE
      )
      
      logrank_df <- length(unique(logrank_detail$group)) - 1
      
      p_value <- pchisq(
        chi_sq_stat,
        df = logrank_df,
        lower.tail = FALSE
      )
      
      logrank <- c(chi_sq = round(chi_sq_stat, 4), p_value = p_value)
    } else { 
      logrank <- NULL
    }
    
    ci_data <- Characterization.rbind(
      lapply(split(agg_plot_data, agg_plot_data$group), function(tmp) {  
        denom <- tmp$total_n_risk * (tmp$total_n_risk - tmp$total_n_event) 
        tmp$p_event <- ifelse(
          tmp$total_n_risk == 0 | denom == 0,
          0,
          tmp$total_n_event / denom
        )
        
        tmp$greenwood_sum <- cumsum(tmp$p_event)
        tmp$se_surv <- tmp$cum_surv * sqrt(tmp$greenwood_sum)
        tmp$lower_95 <- tmp$cum_surv - (1.96 * tmp$se_surv)
        tmp$upper_95 <- tmp$cum_surv + (1.96 * tmp$se_surv)
        
        tmp
      })
    )
    
    # median t2e and 95% CI
    median_time <- Characterization.rbind(
      lapply(split(ci_data, ci_data$group), function(tmp) { 
        data.frame( 
          group = unique(tmp$group)[1],
          Median_Time = Characterization.find_median_intercept(
            time_vec = tmp$time,
            surv_vec = tmp$cum_surv
          ),
          Lower_CI = Characterization.find_median_intercept(
            time_vec = tmp$time,
            surv_vec = tmp$lower_95
          ),
          Upper_CI = Characterization.find_median_intercept(
            time_vec = tmp$time,
            surv_vec = tmp$upper_95
          ),
          stringsAsFactors = FALSE
        )
      })
    )
 
    km_plot <- Characterization.survival_plot(
      ci_data = ci_data,
      outcome = outcome,
      time_points = time_points
    )
    
    # output KM plot to a pdf file
    pdf(file = paste0(control$project_name, '_', outcome, '_KM_plot.pdf'), width=9, height = 7)
    print(km_plot)
    dev.off()
    
    names(agg_stats)[3:5] <- c('n_risk', 'n_event', 'n_censor')
    survival_summary[[outcome]]$risk_table <- as.list(agg_stats)
    survival_summary[[outcome]]$logrank <- logrank 
    survival_summary[[outcome]]$median_time <- as.list(median_time) 
    # survival_summary[[outcome]]$km_plot <- km_plot 
  }
  
  return(survival_summary)
}



# ============================================================
# 13. Federated estimate
# ============================================================
# Characterization.estimate() in FedCharacterization.R