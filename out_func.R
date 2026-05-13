######### out_func: format the outcome data ###############
#' Format outcome GWAS data for TwoSampleMR harmonization
#'
#' Passes EAF to format_data when available (deCODE, INTERMOUNTAIN, cALT, EHR).
#' For outcomes without EAF (biopsy), palindromic SNPs are conservatively
#' dropped by harmonise_data(action = 2).
#'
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
