###### SNPs are not in Outcomes ###### 
find_missing_SNP <- function(exp_dat, out_dat) {
  snps_need_proxy <- setdiff(exp_dat$SNP, intersect(exp_dat$SNP, out_dat$SNP))
  return (snps_need_proxy)
}


###### Preparation function to look for proxied SNPs in the outcome ##################

prep_func <- function(snp_proxy, out_full, input){
  
  for (i in 1:length(snp_proxy)) {
    
    message("Processing batch ", i, " of ", length(snp_proxy))
    
    # i = 4
    exp.UK.clump <- input[[i]]
    
    if(length(snp_proxy[[i]]) == 0) {
      
      print("All exposure IVs found in outcome GWAS.")
      
    } else {
      
      print("Some exposure IVs missing from outcome GWAS.")
      # out_fall = out_GWAS1
      
      missing_SNPs <- snp_proxy[[i]]
      
      for (j in 1:length(missing_SNPs)){
        
        proxy_present <- FALSE
        proxies <- NULL
        
        tryCatch({    
          proxies <- LDproxy(missing_SNPs[[j]], pop = "EUR", r2d = "r2", token = "7c2357903077")
          proxies <- proxies[proxies$R2 > 0.8, ]
          # proxy_present = FALSE
          
        }, error = function(e) {
          cat("An error occurred:", e$message, "\n")
        })
     
        tryCatch({
          if (is.null(proxies) || length(proxies$RS_Number) == 0) {
            
            print(paste0("No proxy SNP available for ", missing_SNPs[[j]]))
            
          } else {
            
            for (k in 2:length(proxies$RS_Number)) {
              
              proxy_present <- proxies$RS_Number[k] %in% out_full$SNP
              
              if (proxy_present) {
                proxy_SNP = proxies$RS_Number[k]
                proxy_SNP_allele_1 = str_sub(proxies$Alleles[k], 2, 2)
                proxy_SNP_allele_2 = str_sub(proxies$Alleles[k], 4, 4)
                original_SNP_allele_1 = str_sub(proxies$Alleles[1], 2, 2)
                original_SNP_allele_2 = str_sub(proxies$Alleles[1], 4, 4)
                break
              }
            }
          }
        }, error = function(e) {
          cat("An error occurred:", e$message, "\n")
        }
        )
        
        if (proxy_present == T) {
          
          print(paste0("Proxy SNP found. ", missing_SNPs[[j]], " replaced with ", proxy_SNP))
          
          proxy_row <- out_full[out_full$SNP == proxy_SNP, ]
          
          # change names to the missing SNPs, namely original SNP
          proxy_row$SNP = missing_SNPs[[j]] 
          proxy_row$BETA = as.numeric(out_full[out_full$SNP == proxy_SNP, "BETA"])
          proxy_row$SE = as.numeric(out_full[out_full$SNP == proxy_SNP, "SE"])
          
          if (out_full[out_full$SNP == proxy_SNP, "A1"] == proxy_SNP_allele_1) proxy_row$A1 = original_SNP_allele_1
          if (out_full[out_full$SNP == proxy_SNP, "A1"] == proxy_SNP_allele_2) proxy_row$A1 = original_SNP_allele_2
          if (out_full[out_full$SNP == proxy_SNP, "A2"] == proxy_SNP_allele_1) proxy_row$A2 = original_SNP_allele_1
          if (out_full[out_full$SNP == proxy_SNP, "A2"] == proxy_SNP_allele_2) proxy_row$A2 = original_SNP_allele_2
          
          ## change other values
          proxy_row$pvalue = as.numeric(out_full[out_full$SNP == proxy_SNP, "pvalue"])
          # proxy_row$sample_size = as.numeric(out_full[out_full$SNP == proxy_SNP, "sample_size"])
          
          if("cases" %in% colnames(out_full)) proxy_row$cases = as.numeric(out_full[out_full$SNP == proxy_SNP, "cases"])
          if("controls" %in% colnames(out_full)) proxy_row$controls = as.numeric(out_full[out_full$SNP == proxy_SNP, "controls"])
          
          proxy_row$chrom = as.numeric(exp.UK.clump[exp.UK.clump$SNP == missing_SNPs[[j]], "chr.exposure"]) # SNPs
          proxy_row$position = as.numeric(exp.UK.clump[exp.UK.clump$SNP == missing_SNPs[[j]], "pos.exposure"]) # SNPs
          # if("AF1" %in% colnames(out_full)) proxy_row$eaf.outcome = as.numeric(out_full[out_full$SNP == proxy_SNP, "AF1"])
          out_full <- rbind(out_full, proxy_row)
        }
        
        if(proxy_present == FALSE) {
          print(paste0("No proxy SNP available for ", missing_SNPs[[j]], " in outcome GWAS."))
        }
      }
    }
  }
  return(out_full)
}

##### pre_function_2 used for single input data, not for a list

prep_func_2 <- function(snp_proxy, out_full, input){
  
  # Convert to data.table for faster operations
  require(data.table)
  
  out_full_dt <- as.data.table(out_full)
  
  setkey(out_full_dt, SNP)  # Index for faster lookups
  
  for (i in 1:length(snp_proxy)) {
    
    message("Processing batch ", i, " of ", length(snp_proxy))
    
    exp.UK.clump <- input
    if(length(snp_proxy[[i]]) == 0) {
      
      print("All exposure IVs found in outcome GWAS.")
      
    } else {
      
      print("Some exposure IVs missing from outcome GWAS.")
      
      missing_SNPs = snp_proxy[[i]]
      
      # Pre-allocate list for proxy rows
      proxy_rows <- vector("list", length(missing_SNPs))
      
      for (j in 1:length(missing_SNPs)){
        proxy_present <- FALSE
        proxies <- NULL
        
        tryCatch({    
          proxies <- LDproxy(missing_SNPs[[j]], pop = "EUR", r2d = "r2", token = "7c2357903077")
          proxies <- proxies[proxies$R2 > 0.8, ]
          
        }, error = function(e) {
          cat("An error occurred:", e$message, "\n")
        })
        
        tryCatch({
          if (length(proxies$RS_Number) == 0) {
            print(paste0("No proxy SNP available for ", missing_SNPs[[j]]))
          } else {
            # Vectorized search for proxy SNP
            proxy_indices <- which(proxies$RS_Number[-1] %in% out_full_dt$SNP)
            
            if(length(proxy_indices) > 0) {
              
              k <- proxy_indices[1] + 1
              proxy_SNP = proxies$RS_Number[k]
              proxy_SNP_allele_1 = str_sub(proxies$Alleles[k], 2, 2)
              proxy_SNP_allele_2 = str_sub(proxies$Alleles[k], 4, 4)
              original_SNP_allele_1 = str_sub(proxies$Alleles[1], 2, 2)
              original_SNP_allele_2 = str_sub(proxies$Alleles[1], 4, 4)
              proxy_present = TRUE
              
            }
          }
        }, error = function(e) {
          cat("An error occurred:", e$message, "\n")
        })
        
        if (proxy_present == TRUE) {
          
          print(paste0("Proxy SNP found. ", missing_SNPs[[j]], " replaced with ", proxy_SNP))
          
          # Create proxy row using data.table syntax
          proxy_row <- out_full_dt[SNP == proxy_SNP, .SD] # .SD returns the subset of data.table for the given SNP
          proxy_row[, SNP := missing_SNPs[[j]]]
          
          # Update alleles
          # if (proxy_row$A1 == proxy_SNP_allele_1) proxy_row[, A1 := original_SNP_allele_1]
          # if (proxy_row$A1 == proxy_SNP_allele_2) proxy_row[, A1 := original_SNP_allele_2]
          # if (proxy_row$A2 == proxy_SNP_allele_1) proxy_row[, A2 := original_SNP_allele_1]
          # if (proxy_row$A2 == proxy_SNP_allele_2) proxy_row[, A2 := original_SNP_allele_2]
          
          if (proxy_row$A1 == proxy_SNP_allele_1) {
            proxy_row[, A1 := original_SNP_allele_1]
          } else if (proxy_row$A1 == proxy_SNP_allele_2) {
            proxy_row[, A1 := original_SNP_allele_2]
          }
          
          if (proxy_row$A2 == proxy_SNP_allele_1) {
            proxy_row[, A2 := original_SNP_allele_1]
          } else if (proxy_row$A2 == proxy_SNP_allele_2) {
            proxy_row[, A2 := original_SNP_allele_2]
          }
          
          # Update other columns
          exp_info <- exp.UK.clump[exp.UK.clump$SNP == missing_SNPs[[j]], ]
          proxy_row[, `:=`(
            chrom = as.numeric(exp_info$chr.exposure),
            position = as.numeric(exp_info$pos.exposure)
          )]
          
          proxy_rows[[j]] <- proxy_row
          
        } else {
          print(paste0("No proxy SNP available for ", missing_SNPs[[j]], " in outcome GWAS."))
        }
      }
      
      # Combine all proxy rows efficiently
      valid_proxy_rows <- Filter(Negate(is.null), proxy_rows)
      if (length(valid_proxy_rows) > 0) {
        proxy_rows_combined <- rbindlist(valid_proxy_rows)
        out_full_dt <- rbindlist(list(out_full_dt, proxy_rows_combined))
      }
    }
  }
  return(as.data.frame(out_full_dt))
}

######### out_func: format the outcome data ###############
# out_func <- function(out_GWAS, snp_exposure) {
#   # Extract outcome SNPs matching the SNPs in the exposure dataset
#   message("Processing batch ", names(out_GWAS))
#   
#   if (length(snp_exposure) > 1) {
#     outcome_var <- format_data(out_GWAS,
#                                type = "outcome",
#                                snps = snp_exposure,
#                                snp_col = "SNP",
#                                phenotype_col = "PHENO",
#                                beta_col = "BETA", 
#                                se_col = "SE", 
#                                effect_allele_col = "A1", 
#                                other_allele_col = "A2",
#                                chr_col = "chrom",
#                                pos_col = "position",
#                                # eaf_col = "maf", 
#                                pval_col = "pvalue",
#                                ncase_col = "cases",
#                                ncontrol_col = "controls",
#                                samplesize_col = "sample_size"
#                                )
#     return(outcome_var)
#   } else if (length(snp_exposure) == 1 && snp_exposure %in% out_GWAS$SNP) {
#     outcome_var <- format_data(out_GWAS,
#                                type = "outcome",
#                                snps = snp_exposure,
#                                snp_col = "SNP",
#                                phenotype_col = "PHENO",
#                                beta_col = "BETA", 
#                                se_col = "SE", 
#                                effect_allele_col = "A1", 
#                                other_allele_col = "A2",
#                                chr_col = "chrom",
#                                pos_col = "position",
#                                # eaf_col = "maf", 
#                                pval_col = "pvalue",
#                                ncase_col = "cases",
#                                ncontrol_col = "controls",
#                                samplesize_col = "sample_size"
#                                )
#     return(outcome_var)
#   } else {
#     print("No available in Outcome")
#   }
# }

#' @param out_GWAS Data frame of outcome GWAS summary statistics
#' @param snp_exposure Character vector of exposure SNP rsIDs
#' @return Formatted outcome data frame, or NULL if no matching SNPs

out_func <- function(out_GWAS, snp_exposure) {
  message("Processing batch ", names(out_GWAS))
  
  # Pass EAF when the outcome GWAS reports it
  has_eaf <- "EAF" %in% colnames(out_GWAS)
  
  common_args <- list(
    type = "outcome",
    snps = snp_exposure,
    snp_col = "SNP",
    phenotype_col = "PHENO",
    beta_col = "BETA",
    se_col = "SE",
    effect_allele_col = "A1",
    other_allele_col = "A2",
    chr_col = "chrom",
    pos_col = "position",
    pval_col = "pvalue",
    ncase_col = "cases",
    ncontrol_col = "controls",
    samplesize_col = "sample_size"
  )
  if (has_eaf) common_args$eaf_col <- "EAF"
  
  if (length(snp_exposure) > 1) {
    outcome_var <- do.call(format_data, c(list(out_GWAS), common_args))
    return(outcome_var)
  } else if (length(snp_exposure) == 1 && snp_exposure %in% out_GWAS$SNP) {
    outcome_var <- do.call(format_data, c(list(out_GWAS), common_args))
    return(outcome_var)
  } else {
    message("No available in Outcome")
    return(NULL)
  }
}

######## conditional F-statistic, filtering out ###############
fstat_fun <- function(snp_data){
  
  # snp_data <- res_df[res_df$mr_keep = T,]
  snp_data$F_stat <- (snp_data$beta.exposure/snp_data$se.exposure)^2
  snp_data$weak_snp <- ifelse(snp_data$F_stat < 10, "yes", "no")
  snp_data$maf = ifelse(snp_data$eaf.exposure > 0.5, 1 - snp_data$eaf.exposure, snp_data$eaf.exposure)
  snp_data = snp_data %>% filter(weak_snp == "no")
  
  return(snp_data)
}

## steiger_fun ----
steiger_fun <- function(snp_data, prevalence = 0.25){
  snp_data$units.exposure <- "SD"
  snp_data$units.outcome <- "log odds" 
  snp_data$prevalence.outcome <- prevalence
  
  # when outcome EAF is missing, use exposure EAF as proxy
  if (all(is.na(snp_data$eaf.outcome))) {
    snp_data$eaf.outcome <- snp_data$eaf.exposure
  }
  
  
  # Steiger filtering
  snp_data2 <- TwoSampleMR::steiger_filtering(snp_data)
  
  keep <- which(snp_data2$steiger_dir | (!snp_data2$steiger_dir & snp_data2$steiger_pval > 0.05))
  snp_data2 <- snp_data2[keep, ]
  
  return(snp_data2)
}


####### mr_full function to get the result ##########
mr_full <- function(dat) {
  
  ## set up a list
  Met_to_MASLD_mr <- list()
  
  for (i in 1:length(dat)) {
    Met_to_MASLD_mr1 <- TwoSampleMR::mr(dat[[i]], method_list = c("mr_ivw_mre",
                                                     "mr_ivw_fe",
                                                     "mr_weighted_mode",
                                                     "mr_simple_mode",
                                                     "mr_wald_ratio",
                                                     "mr_egger_regression",
                                                     "mr_weighted_median"))
    # MR results to export
    mr_add_res_table <- Met_to_MASLD_mr1 %>% 
      dplyr::select(c("exposure", "outcome", "method", "nsnp", 
               "b", "se", "pval"))
    
    # If only one SNP can't compute heterogeneity
    if (nrow(dat[[i]]) >= 2) { 
      q_stat <- mr_heterogeneity(dat[[i]])[, c("method","Q","Q_pval")]
      
    } else{
      q_stat <- data.frame("method" = c("MR Egger","Inverse variance weighted"), 
                           "Q" = c(NA, NA),
                           "Q_pval" = c(NA,NA))
    }
    
    mr_add_res_table <- merge(mr_add_res_table, q_stat, by="method", all.x = T)
    mr_add_res_table <- mr_add_res_table[,c("exposure", "outcome", "method", "nsnp", "b", "se", "pval", "Q","Q_pval")]
    
    ## Initialize Egger columns
    mr_add_res_table$Egger_intercept <- NA                                                                                                                                                                                
    mr_add_res_table$E_se_i <- NA
    mr_add_res_table$E_pval_i <- NA  
    
    ## MR-Egger additional statistics
    if (nrow(dat[[i]]) >= 3) {
      mr_egger_res <- mr_egger_regression(b_exp = dat[[i]]$beta.exposure, 
                                          b_out = dat[[i]]$beta.outcome, 
                                          se_exp = dat[[i]]$se.exposure,
                                          se_out = dat[[i]]$se.outcome)
      mr_add_res_table$Egger_intercept[which(mr_add_res_table$method == "MR Egger")] <- mr_egger_res$b_i
      mr_add_res_table$E_se_i[which(mr_add_res_table$method == "MR Egger")] <- mr_egger_res$se_i                                                                                                                              
      mr_add_res_table$E_pval_i[which(mr_add_res_table$method == "MR Egger")] <- mr_egger_res$pval_i  
      
    }
    
    Met_to_MASLD_mr[[i]] <- generate_odds_ratios(mr_add_res_table)
  }
  
  return(Met_to_MASLD_mr)
}

## Function to leave-one-out analysis
perform_loo_analysis <- function(dat, exposure_interest, pval_threshold, cohort){
  
  for (i in 1:length(dat)) {
    print(i)
    res_loo <- mr_leaveoneout(dat[[i]])
    
    filename_loo <- dat[[i]]$exposure[1]
    
    if (filename_loo %in% exposure_interest) {
      filename_loo <- gsub("\\:", "_", filename_loo)
      filename_loo <- gsub("/", "_", filename_loo)
      
      p1 <- mr_leaveoneout_plot(res_loo) 
      ggsave(p1[[1]], file = paste0("./2-sample-plots/",i, "_", filename_loo, "_", pval_threshold, "_", cohort,"_final.pdf"), width = 7, height = 10)
      
    }
  }
}

## Function to plot scatter
#Create function for plotting results for different outcomes
plot_scatter <- function(results, data, base_size, legend_size) {
  
  p <- mr_scatter_plot(results, data)[[1]] +
    theme_minimal(base_size = base_size) +
    theme(legend.title = element_blank(),
          legend.text = element_text(size = legend_size),
          legend.position = "top",
          plot.background = element_rect(fill = "white", color = "white"))
  
  return(p)
}

## MR-PRESSO
### MR-presso-full function
mr_presso_full <- function(dat, EXPOSURE, OUTCOME) {
  
  if(nrow(dat) > 3) {
    
    require(MRPRESSO)
    result2 = mr_presso(BetaOutcome = "beta.outcome",
              BetaExposure = "beta.exposure",
              SdOutcome = "se.outcome",
              SdExposure = "se.exposure",
              OUTLIERtest = TRUE, 
              DISTORTIONtest = TRUE, 
              data = dat, 
              NbDistribution = 1000, 
              SignifThreshold = 0.05)
    
    main_results <- result2$`Main MR results`
    main_results_df <- as.data.frame(main_results)
    
    # global_test_pvalue <- as.numeric(sub("<", "", mr_results[[1]]$`MR-PRESSO results`$`Global Test`$Pvalue))
    
    global_test_pvalue <-  result2$`MR-PRESSO results`$`Global Test`$Pvalue
    global_test_rssobs <- result2$`MR-PRESSO results`$`Global Test`$RSSobs
    distortion_test_pvalue <- result2$`MR-PRESSO results`$`Distortion Test`$Pvalue
    distortion_coeff <- result2$`MR-PRESSO results`$`Distortion Test`$`Distortion Coefficient`
    outliers <- length(result2$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`)
    
    # Adding MR-PRESSO results to the main results data frame
    main_results_df$global_test_pvalue <- global_test_pvalue
    main_results_df$global_test_rssobs <- global_test_rssobs
    main_results_df$distortion_test_pvalue <- distortion_test_pvalue
    main_results_df$distortion_coeff <- distortion_coeff
    # main_results_df$nb_distribution_set <- nb_distribution
    
    # Rename column
    main_results_df <- main_results_df %>% rename(exposure = "Exposure",
                                                  method = "MR Analysis",
                                                  b = "Causal Estimate",
                                                  sd = "Sd",
                                                  pval = "P-value",
                                                  tstat = "T-stat")
    
    # Add number of snps (remove outliers)
    main_results_df$nsnp <- ifelse(main_results_df$method == "Raw", nrow(dat), nrow(dat) - outliers)
    
    # Add se
    main_results_df$se <- abs(main_results_df$b) / main_results_df$tstat
    
    # Add exposure and outcome
    main_results_df$exposure <- EXPOSURE
    main_results_df$outcome <- OUTCOME
    
    # Reordering columns
    main_results_df <- main_results_df %>% select(exposure, outcome, method, nsnp, b, se, pval, everything())
    
    return(main_results_df)
  } else {
    message("Not enough SNPs for MR-PRESSO (need > 3, got", nrow(dat), ")")
    return(NULL)
  }
  
}

### Volcano plot
volcano_p <- function(data, method, sensitivity_analysis = 'random_effect', pvalue_threshold) {
  
  if (method == "random_effect") {
    
    plot_random = data %>% 
      select(exposure, OR.random, p.random.fdr) %>% 
      dplyr::mutate(p.random.fdr2 = -log10(p.random.fdr)) 
    
    plot_random$p.random.fdr.sig <- ifelse(plot_random$p.random.fdr < .05 & plot_random$OR.random > 1, "Yes-Increase", 
                                           ifelse(plot_random$p.random.fdr < .05 & plot_random$OR.random < 1, "Yes-Decrease", "No"))
    
    plot_random$p.random.fdr.sig <- factor(plot_random$p.random.fdr.sig, levels = c("Yes-Decrease", "No", "Yes-Increase"))
    
    label_metabolites <- subset(plot_random, p.random.fdr < 0.05)$exposure
    plot_random$delabel <- ifelse(plot_random$exposure %in% label_metabolites, plot_random$exposure, NA)
    
    p <- ggplot(data = plot_random, aes(x = OR.random, y = p.random.fdr2, col = p.random.fdr.sig, label = delabel)) +
      geom_vline(xintercept =  1, col = "gray", linetype = "dashed") +
      geom_hline(yintercept =  -log10(0.05), col = "gray", linetype = "dashed") +
      geom_point(size = 2) +
      scale_color_manual(values = c("#00AFBB","grey", "#bb0c00"),
                         labels = c("Significant-Decrease", "No-significant", "Significant-Increase")) +
      labs(color = "Group", x = "OR", y = expression("-log"[10]*"P_adj")) +
      ggtitle(paste0(sensitivity_analysis, "_", method, "_",  pvalue_threshold)) +
      geom_text_repel(max.overlaps = Inf) + xlim(0, 2)
    
  } else {
    plot_fixed = data %>% 
      select(exposure, OR.fixed, p.fixed.fdr) %>% 
      dplyr::mutate(p.fixed.fdr2 = -log10(p.fixed.fdr)) 
    
    plot_fixed$p.fixed.fdr.sig <- ifelse(plot_fixed$p.fixed.fdr < .05 & plot_fixed$OR.fixed > 1, "Yes-Increase", 
                                         ifelse(plot_fixed$p.fixed.fdr < .05 & plot_fixed$OR.fixed < 1, "Yes-Decrease", "No"))
    
    plot_fixed$p.fixed.fdr.sig <- factor(plot_fixed$p.fixed.fdr.sig, levels = c("Yes-Decrease", "No", "Yes-Increase"))
    
    label_metabolites <- subset(plot_fixed, p.fixed.fdr < 0.05)$exposure
    plot_fixed$delabel <- ifelse(plot_fixed$exposure %in% label_metabolites, plot_fixed$exposure, NA)
    
    p <- ggplot(data = plot_fixed, aes(x = OR.fixed, y = p.fixed.fdr2, col = p.fixed.fdr.sig, label = delabel)) +
      geom_vline(xintercept =  1, col = "gray", linetype = "dashed") +
      geom_hline(yintercept =  -log10(0.05), col = "gray", linetype = "dashed") +
      geom_point(size = 2) +
      scale_color_manual(values = c("#00AFBB","grey", "#bb0c00"),
                         labels = c("Significant-Decrease", "No-significant", "Significant-Increase")) +
      labs(color = "Group", x = "OR", y = expression("-log"[10]*"P_adj")) +
      ggtitle(paste0(sensitivity_analysis, "_", method, "_",  pvalue_threshold)) +
      geom_text_repel(max.overlaps = Inf) + xlim(0, 2)
  }
  return(p)
}


# ####### Meta-analysis function #####
# meta_func <- function(data, method_varname, exp_varname, 
#                       out1 = "NAFLD_Biopsy", out2 = "NAFLD_MVP_cohort", out3 = "Medical_Record_NAFLD"){
#   
#   # data = Met_1e6_res
#   # method_varname = 'Inverse variance weighted'
#   # exp_varname = 'alanine'
#   input <- data[data$method == method_varname & data$exposure == exp_varname & 
#                   (data$outcome == "NAFLD_Biopsy" | data$outcome == "NAFLD_MVP_cohort" | 
#                      data$outcome == "Medical_Record_NAFLD"), ]
#   
#   # Ensure no missing values in the necessary columns
#   input <- input[!is.na(input$b) & !is.na(input$se), ]
#   
#   library(meta)
#   m.gen <- metagen(TE = b,
#                    seTE = se,
#                    data = input,
#                    sm = "OR",
#                    common  = TRUE,
#                    random = TRUE,
#                    method.tau = "REML",
#                    method.random.ci = "HK",
#                    comb.random = TRUE, comb.fixed = TRUE) # Hartung-Knapp method
#   
#   summary_m.gen  <- summary(m.gen)
#   k = m.gen$k
#   
#   or.tibble <- as_tibble(exp(summary_m.gen$random$TE))
#   ci_lower.tibble <- as_tibble(exp(summary_m.gen$random$lower))
#   ci_upper.tibble <- as_tibble(exp(summary_m.gen$random$upper))
#   
#   or.fixed.tibble <- as_tibble(exp(summary_m.gen$fixed$TE))
#   ci_lower.fixed.tibble <- as_tibble(exp(summary_m.gen$fixed$lower))
#   ci_upper.fixed.tibble <- as_tibble(exp(summary_m.gen$fixed$upper))
#   
#   TE.tibble <- as_tibble(m.gen$TE.random)
#   se.tibble <- as_tibble(m.gen$seTE.random)
#   p.tibble <- as_tibble(m.gen$pval.random)
#   
#   TE.fixed.tibble <- as_tibble(m.gen$TE.fixed)
#   se.fixed.tibble <- as_tibble(m.gen$seTE.fixed)
#   p.fixed.tibble <- as_tibble(m.gen$pval.fixed)
#   
#   tau2.tibble <- as_tibble(m.gen$tau2)
#   I2.tibble <- as_tibble(m.gen$I2)
#   Q.tibble <- as_tibble(m.gen$Q)
#   Q_pavlue <- as_tibble(m.gen$pval.Q)
#   
#   #combine tibbles and change column names
#   tibble <- cbind(k, TE.tibble, se.tibble, or.tibble, ci_lower.tibble, ci_upper.tibble, p.tibble,
#                   TE.fixed.tibble, se.fixed.tibble, or.fixed.tibble, 
#                   ci_lower.fixed.tibble, ci_upper.fixed.tibble,
#                   p.fixed.tibble, tau2.tibble, I2.tibble, Q.tibble, Q_pavlue)
#   
#   colnames(tibble) <- c("N", "b.random", "se.random", "OR.random", "OR_lower.random", "OR_upper.random", "pval.random", 
#                         "b.fixed", "se.fixed", "OR.fixed", "OR_lower.fixed", "OR_upper.fixed", "pval.fixed", 
#                         "tau2", "I2", "Q", "Q_pav")
#   
#   tibble$exposure <- exp_varname
#   tibble$method <- method_varname
#   
#   return(tibble)
# }