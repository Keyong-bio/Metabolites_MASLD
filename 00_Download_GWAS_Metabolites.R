# Download GWAS data for metabolites and perform two-sample MR analysis
# Author: Keyong Deng, LUMC, Netherlands
# Date: 2024-01-15, Revised 2025-July, Refactored 2026-April

## 2.1 Select instruments at p < 5e-8 ---
data_5e8_raw <- load_and_format(5e-8, met_gwas_info)
data_5e8 <- remove_empty_metabolites(data_5e8_raw)
message(length(data_5e8), " metabolites with SNPs at p < 5e-8")

## 2.2 Select instruments at p < 1e-6 ---
data_1e6_raw <- load_and_format(1e-6, met_gwas_info)
data_1e6 <- remove_empty_metabolites(data_1e6_raw)
message(length(data_1e6), " metabolites with SNPs at p < 1e-6")

## Save formatted data before clumping
save(data_5e8, data_1e6, file = file.path(dir_clsa, "GWAS_Met_CLSA_formatted.Rdata"))

## 2.3 Clump instruments ---
data_5e8_clumped <- clump_metabolites(data_5e8)
data_1e6_clumped <- clump_metabolites(data_1e6)


# PART 3: Two-Sample MR -- Biopsy-proven NAFLD Outcome --------------------

## 3.1 Load outcome GWAS ---
out_gwas_biopsy <- fread(file = "GWAS_NAFLD/Biopsy_study/01_Biopsy_NAFLD_GWAS/GCST90011885_buildGRCh37.tsv.gz") %>%
  as.data.frame()
colnames(out_gwas_biopsy) <- c("SNP", "pvalue", "chrom", "position", "A1", "A2",
                                "OR", "lowci", "highci", "BETA", "SE")
out_gwas_biopsy <- out_gwas_biopsy %>%
  mutate(
    cases = 1483,
    controls = 17781,
    sample_size = cases + controls,
    PHENO = "NAFLD_Biopsy"
  )

## 3.2 MR with p < 1e-6 threshold ---
outcome_1e6 <- extract_outcomes(data_1e6_clumped, out_gwas_biopsy)
harmonized_1e6 <- harmonize_pairs(data_1e6_clumped, outcome_1e6)

mr_results_1e6 <- run_mr_analysis(harmonized_1e6)

# Cochran's Q heterogeneity test
cochran_q_1e6 <- do.call(rbind, lapply(harmonized_1e6, mr_heterogeneity))
write.table(cochran_q_1e6, file = "GWAS_Results/Met_to_NAFLD_Biopsy_1E6_Cochran_Q.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

# Egger intercept pleiotropy test (BUG FIX: was mr_heterogeneity, should be mr_pleiotropy_test)
egger_intercept_1e6 <- do.call(rbind, lapply(harmonized_1e6, mr_pleiotropy_test))
write.table(egger_intercept_1e6, file = "GWAS_Results/Met_to_NAFLD_Biopsy_1E6_egger.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

# MR-PRESSO
mr_presso_1e6 <- run_mr_presso(harmonized_1e6)

## 3.3 MR with p < 5e-8 threshold ---
outcome_5e8 <- extract_outcomes(data_5e8_clumped, out_gwas_biopsy)

# Remove metabolites with no matching SNPs in outcome
valid_pairs <- vapply(outcome_5e8, function(x) !is.null(x) && nrow(x) > 0, logical(1))
data_5e8_clumped_valid <- data_5e8_clumped[valid_pairs]
outcome_5e8_valid <- outcome_5e8[valid_pairs]
message(length(data_5e8_clumped_valid), " metabolites with matched outcome SNPs at 5e-8")

harmonized_5e8 <- harmonize_pairs(data_5e8_clumped_valid, outcome_5e8_valid)
mr_results_5e8 <- run_mr_analysis(harmonized_5e8)
