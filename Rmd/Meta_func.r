# Meta-analysis across outcome GWASs
# fixed and random effect 
# Filters MR results by method and exposure, then meta-analysis effect sizes
# across the supplied outcome GWASs using meta::metagen() with REML and 
# Hartung-Knapp adjustment

#' @param data Data frame of MR results with columns: method, exposure, b, se
#' @param method_varname MR method to filter on
#' @param exp_varname Exposure to filter on 
#' @param outcomes Character vector of outcome GWASs to include
#' @param nsnp_col Name of the column holding the SNP count per MR estimates
#' 
#' @return A one-row tibble of pooled estimates, or NULL if fewer than 2 studies
#' remian after filtering (Hartung-knapp requires k >= 2)
#' 
# HK as the default for random-effects meta-analysis
# with large k, HK and DL converge
# NOTE: `data$b` must be log-OR (not OR).                                                                                                                                           
# `sm = "OR"` + exp(m$TE.*) assumes log-scale input. 

meta_fun <- function(data, 
                     method_varname, 
                     exp_varname, 
                     outcomes = c("MASLD_Biopsy",
                                  "MASLD_MVP",
                                  "MASLD_EHR"),
                     nsnp_col = "nsnp") {
  
  # warn if required outcome is absent from the data
  missing_out <- setdiff(outcomes, unique(data$outcome))
  if (length(missing_out) > 0) {
    warning("Outcomes not found in data: ",
            paste(missing_out, collapse = ", "))
  }
  
  # filter to the requested method/exposure/outcomes, and drop rows with missing b/se
  input <- data[data$method %in% method_varname &
                  data$exposure == exp_varname &
                  data$outcome %in% outcomes &
                  !is.na(data$b) & !is.na(data$se),]
  
  missing_after_filter <- setdiff(outcomes, unique(input$outcome))
  if (length(missing_after_filter) > 0) {                                                                                                                                               
    warning(sprintf("For %s: outcomes missing after filter: %s",                                                                                                                        
                    exp_varname,                                                                                                                                                        
                    paste(missing_after_filter, collapse = ", ")))                                                                                                                    
  }
  input <- input[order(match(input$outcome, outcomes)), ]
  
  # hartung-knapp needs at least 3 studies
  if (nrow(input) < 3) {
    warning(sprintf("Skipping %s / %s: only %d study(ies) after filtering.",
                    exp_varname, 
                    paste(method_varname, collapse = "+"), 
                    nrow(input)))
    return(NULL)
  }
  
  # SNP count
  if (nsnp_col %in% names(input)) {
    nsnp_vec <- input[[nsnp_col]]
    nsnp_by_out <- paste(paste0(input$outcome, ":", nsnp_vec),
                         collapse = ";")
  } else {
    warning("Column '", nsnp_col, "' not found; nsnp field will be NA.")
    nsnp_by_out <- NA_character_
  }
  
  # Meta-analysis
  # Equal weigthing under high heterogeneity is the model saying: can not trust the biggest study,
  # but hear from everyone roughly equally
  # se(b_ivw) = 1/√N_eff
  # wᵢ = 1 / (seᵢ² + τ²) -> larger effect N get more weight
  m <- meta::metagen(TE = b,
                     seTE = se,
                     data = input,
                     sm = "OR",
                     common = TRUE,
                     random = TRUE,
                     # between-study variance, random-effects pool: 1/(se2 + tau2)
                     # larger tau2 get more equal weight, 
                     # random-effects model assumes each study estimates a different true effect
                     # drawn from a distribution with variance tau2
                     method.tau = "REML",
                     method.random.ci = "HK"
                     # adhoc.hakn.ci = "se"
                     )
  
  tibble::tibble(
    exposure = exp_varname,
    method_requested = paste(method_varname, collapse = "+"),
    method_used = paste(unique(input$method), collapse = ";"),
    N = m$k,
    outcomes_included = paste(input$outcome, collapse = ";"),
    
    # SNP instrument counts
    nsnp_by_outcome = nsnp_by_out,
    
    # random effect
    b.random = m$TE.random,
    se.random = m$seTE.random,
    OR.random = exp(m$TE.random),
    OR_lower.random = exp(m$lower.random),
    OR_upper.random = exp(m$upper.random),
    pval.random = m$pval.random,
    
    # fixed effect
    b.fixed = m$TE.common,
    se.fixed = m$seTE.common,
    OR.fixed = exp(m$TE.common),
    OR_lower.fixed = exp(m$lower.common),
    OR_upper.fixed = exp(m$upper.common),
    pval.fixed = m$pval.common,
    
    # heterogeneity
    # tau2 = 0 means the random-effects model collapses to the fixed-effect model
    tau2 = m$tau2,
    I2 = m$I2,
    Q = m$Q,
    Q_pval = m$pval.Q
  )
  
  }