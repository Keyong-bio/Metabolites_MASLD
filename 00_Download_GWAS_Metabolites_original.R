
# Load Packages -----------------------------------------------------------
pacman::p_load(
  data.table,
  ieugwasr,
  openxlsx,
  dplyr,
  TwoSampleMR,
  stringr,
  tidyr,
  gwasrapidd,
  purrr,
  MRPRESSO
)

source("Functions.R")

# Helper Functions -------------------------------------------------------

# "Remove empty (NA/NULL)" entries from a list of metabolite data
remove_empty_metabolites <- function(data_list) {
  keep <- vapply(data_list, function(x) !is.null(nrow(x)), logical(1))
  data_list[keep]
}

# ' Clump each metabolite's instruments with error handling
clump_metabolites <- function(data_list) {
  results <- lapply(data_list, function(x) {
    tryCatch(
      clump_data(x),
      error = function(e) {
        cat("ERROR:", conditionMessage(e), "\n")
        NULL
      }
    )
  })
  discard(results, is.null)
}

#' Extract outcome data for a list of clumped exposure datasets
extract_outcomes <- function(clumped_list, out_gwas) {
  lapply(clumped_list, function(x) {
    out_func(out_GWAS = out_gwas, snp_exposure = x$SNP)
  })
}

#' Harmonize exposure-outcome pairs and filter palindromic SNPs
harmonize_pairs <- function(exposure_list, outcome_list, action = 3) {
  results <- Map(function(exp, out) {
    harm <- harmonise_data(exp, outcome_dat = out, action = action)
    harm %>% dplyr::filter(mr_keep == TRUE)
  }, exposure_list, outcome_list)
  discard(results, ~ nrow(.) == 0)
}

#' Run MR analysis on harmonized datasets
run_mr_analysis <- function(harmonized_list,
                            methods = c("mr_ivw_mre", "mr_ivw_fe",
                                        "mr_weighted_mode", "mr_wald_ratio",
                                        "mr_egger_regression", "mr_weighted_median")) {
  results <- lapply(harmonized_list, function(dat) {
    mr_result <- mr(dat, method_list = methods)
    generate_odds_ratios(mr_result)
  })
  do.call(rbind, results)
}

#' Run MR-PRESSO on harmonized datasets (requires > 3 SNPs)
run_mr_presso <- function(harmonized_list, nb_dist = 10000) {
  lapply(seq_along(harmonized_list), function(i) {
    dat <- harmonized_list[[i]]
    if (nrow(dat) <= 3) {
      message("Metabolite ", i, ": <4 SNPs, skipping MR-PRESSO")
      return(NULL)
    }
    tryCatch(
      mr_presso(
        BetaOutcome = "beta.outcome",
        BetaExposure = "beta.exposure",
        SdOutcome = "se.outcome",
        SdExposure = "se.exposure",
        OUTLIERtest = TRUE,
        DISTORTIONtest = TRUE,
        data = dat[, c("SNP", "beta.outcome", "beta.exposure", "se.outcome", "se.exposure")],
        NbDistribution = nb_dist
      ),
      error = function(e) {
        cat("MR-PRESSO ERROR for metabolite", i, ":", conditionMessage(e), "\n")
        NULL
      }
    )
  })
}

# PART 1: Download GWAS Data (Chen et al., Nature Genetics, PMID: 36635386) ----

if (!dir.exists("./GWAS_Metabolites")) dir.create("./GWAS_Metabolites")

## 1.1 Retrieve study metadata from GWAS Catalog ---
s1 <- get_studies(pubmed_id = "36635386") 

s1_info <- cbind(s1@studies$initial_sample_size, 
              s1@studies$reported_trait, 
              s1@studies$study_id, 
              s1@ancestral_groups$ancestral_group) %>% 
  as.data.frame() %>% 
  setNames(c("Size", "Trait", "Study_id", "Ancestry")) %>% 
  filter(Ancestry == "European") %>% 
  mutate(
    Size = as.numeric(gsub(",", "", gsub(" European ancestry individuals", "", Size))),
    Trait = sub(" levels$", "", Trait),
    Trait_lower = tolower(Trait)
  )
  
## 1.2 Load NEO metabolite names and clean ---
data_neo <- read.xlsx("./NEO_Study_Tariq/NEO", sheet = 1, startRow = 3, colNames = TRUE)
data_neo <- data_neo[seq_len(118), ]  # 118 metabolites
colnames(data_neo)[10] <- "Sample.size.2"

# Clean metabolite names: remove footnotes, trailing spaces, formatting artifacts
data_neo$Metabolite.Name <- data_neo$Metabolite.Name %>%
  # replace with no space
  gsub(" \\*", "", .) %>%
  # replace all [0-9] with no space
  gsub("\\[[0-9]\\]", "", .) %>%
  gsub("\\*", "", .) %>%
  gsub("X - ", "X-", .) %>%
  trimws()

## 1.3 Match NEO metabolites to GWAS Catalog IDs ---
# data_neo$Metabolite.Name2 <- tolower(data_neo$Metabolite.Name)
# s1.1$Trait2 <- tolower(s1.1$Trait)
# data_neo_new <- left_join(data_neo, s1.1, by = c("Metabolite.Name2" = "Trait2")) # merge two dataframe
# sum(!is.na(data_neo_new$Study_id)) # 82 metabolites are available

data_neo_new <- data_neo_new[order(data_neo_new$Metabolite.Name, decreasing = F),]

tempdf <- drop_na(data_neo_new[,12:15]) # omit NA rows
tempdf$Study_id[1]
# fwrite(tempdf, file = "/Users/keyongdeng/Desktop/Analysis-Project1/05-Data/Download_Metabolites.txt", sep = "\t")

## 1.2. Download dataset through url -----------------------------------------------------------
# - use the function: download.file()
# - set the options() function for timeout argument, larger dataset needs larger number
# - Manually add the link for downloading, based on GCST Number in GWAS Catalog


# Check the downloaded dataset  -------------------------------------------
# GCST90200666_buildGRCh38.tsv.gz
rm(list = ls())

DownloadGWAS <- read.delim2(file = "./NEO_Study_Tariq/Download_Metabolites.txt")

DownloadGWAS$Link <- paste0(DownloadGWAS$Link, DownloadGWAS$Study_id, "_buildGRCh38.tsv.gz")
head(DownloadGWAS$Link)

# Download files
dir.file = "./GWAS_Metabolites/GWAS_Met_CLSA/"

# replace any all non alphanumeric characters by underscores
DownloadGWAS$Trait_2 <- gsub("[^[:alnum:]]+","_",DownloadGWAS$Trait) 

options(timeout = 500) # set default timeout to large number for downloading large dataset

for (i in 1:length(DownloadGWAS$Link)) {
  url <- DownloadGWAS$Link[i]
  download.file(url, destfile = file.path(dir.file, paste0(DownloadGWAS$Study_id[i], 
                                                           "_", DownloadGWAS$Trait_2[i],".gz")))
}


# PART2 -------------------------------------------------------------------
# 2. Perform data formating --------------------------------------------------

tempfile = fread(file = paste0(main.dir,"NEO_Study_Tariq/Download_Metabolites.txt"))

Met_GWAS_name <- list.files(path = "GWAS_Met/") %>% as.data.frame()
names(Met_GWAS_name) <- "name"

Met_GWAS_name$ID <- str_split(Met_GWAS_name$name, pattern = "_", simplify = T)[,1]
Met_GWAS_info <- inner_join(Met_GWAS_name, tempfile, by = c("ID" = "Study_id")) 

Loaddat <- function(p_val_threshold){
  
  # Set a output = list() 
  IV_Met_NoClump = list() 
  filepath = "./GWAS_Metabolites/GWAS_Met_CLSA/"

  for (i in 1:82) {
    
    # follow the process
    print(paste0("-----", i , "------")) 
    
    dat <- fread(input = paste0(filepath, Met_GWAS_info$name[[i]]))
    
    IV_METABOLITS <- dat %>% filter(p_value < p_val_threshold) %>% as.data.frame()
    
    if (nrow(IV_METABOLITS) == 0 | sum(!is.na(IV_METABOLITS$variant_id)) == 0) {
      IV_Met_NoClump[[i]] <- NA 
      
    } else {
      
      IV_METABOLITS$PHENO <- paste0(Met_GWAS_info$Trait[[i]], "_",  p_val_threshold)
      IV_METABOLITS$Samplesize <- Met_GWAS_info$Size[[i]]
      IV_METABOLITS <- TwoSampleMR::format_data(IV_METABOLITS, # should be data.frame 
                                   type= "exposure",
                                   phenotype_col = "PHENO",
                                   snp_col = "variant_id",
                                   beta_col = "beta",
                                   se_col = "standard_error",
                                   eaf_col = "effect_allele_frequency",
                                   pval_col = "p_value",
                                   effect_allele_col = "effect_allele",
                                   other_allele_col = "other_allele",
                                   samplesize_col = "Samplesize",
                                   chr_col = "chromosome",
                                   pos_col = "base_pair_location") 
      
      IV_Met_NoClump[[i]] <- IV_METABOLITS
      
    }
    rm(dat)
  }
  
  return(IV_Met_NoClump)
}

# select instruments with strict genome-wide significance p_value 5e-8
data1_5e_8 <- Loaddat(5e-8) 

# If there any metabolites doesn't have SNPs with p_value < 5e-8, then exclude these metabolites
empty_metabolite <- c()
for (i in 1:length(data1_5e_8)) {
  if(is.null(nrow(data1_5e_8[[i]]))){
    empty_metabolite <- rbind(empty_metabolite, i)
  }
}

data1_5e_8_full <- data1_5e_8[setdiff(1:82, empty_metabolite)] ## 69 metabolites
save(data1_1e_6_full, data1_5e_8_full, file = "./GWAS_Metabolites/GWAS_Met_CLSA/GWAS_Met_CASL.Rdata")

## Clumping data: 5e-8
library(purrr)

## clump function for each metabolites
data1_5e_8_clump <- list()
for (i in 1:length(data1_5e_8)) {
  tryCatch({
    data1_5e_8_clump[[i]] <- clump_data(data1_5e_8_full[[i]])
  }, error=function(e) {cat("ERROR :",conditionMessage(e), "\n")}) # skip the error 
}

data1_5e_8_clump <- do.call(rbind, data1_5e_8_clump)

#### using different threshold to select SNPs
data1_1e_6 <- Loaddat(1e-6) # select instruments with strict genome-wide significance p_value 1e-6

## If there any metabolites doesn't have SNPs with p_value < 1e-6, then exclude these metabolites
empty_metabolite <- c()
for (i in 1:length(data1_1e_6)) {
  if(is.null(nrow(data1_1e_6[[i]]))){
    empty_metabolite <- rbind(empty_metabolite, i)
  }
}

## 82 metabolites
data1_1e_6_full <- data1_1e_6[setdiff(1:82, empty_metabolite)] 

## clump function for each metabolites
data1_1e_6_clump <- list()
for (i in 1:length(data1_1e_6_full)) {
  tryCatch({
    data1_1e_6_clump[[i]] <- clump_data(data1_1e_6_full[[i]])
  }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")}) # skip the error 
}

data1_1e_6_clump_2 <- do.call(rbind, data1_1e_6_clump)

### Include the outcome GWAS
### 1. NAFLD Biopsy
# Load Outcome GWAS
out_GWAS1 <- fread(file = "GWAS_NAFLD/Biopsy_study/01_Biopsy_NAFLD_GWAS/GCST90011885_buildGRCh37.tsv.gz") %>% as.data.frame()
colnames(out_GWAS1)<- c("SNP", "pvalue", "chrom", "position", "A1", "A2", "OR", "lowci", "highci", "BETA", "SE")
out_GWAS1 <- out_GWAS1 %>%
  mutate(cases = 1483,
         controls = 17781,
         sample_size = 1483+17781,
         PHENO = "NAFLD_Biopsy")

out_func <- function(out_GWAS, snp_exposure) {
  # Extract outcome SNPs matching the SNPs in the exposure dataset
  if (length(snp_exposure) > 1) {
    outcome_var <- format_data(out_GWAS,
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
                # eaf_col = "maf", 
                pval_col = "pvalue",
                ncase_col = "cases",
                ncontrol_col = "controls",
                samplesize_col = "sample_size")
    return(outcome_var)
    
  } else if (length(snp_exposure) == 1 && snp_exposure %in% out_GWAS$SNP) {
    outcome_var <- format_data(out_GWAS,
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
                               # eaf_col = "maf", 
                               pval_col = "pvalue",
                               ncase_col = "cases",
                               ncontrol_col = "controls",
                               samplesize_col = "sample_size")
    return(outcome_var)
  } else {
    print("No available in Outcome")
  }
}

# Exclude the NULL data frame
data1_1e_6_clump_full <- purrr::discard(data1_1e_6_clump, ~is.null(.) == T) 

Met_Biopsy_NAFLD <- list()
for (i in 1:length(data1_1e_6_clump_full)) {
  # i = 1 
  temp1 = data1_1e_6_clump_full[[i]]$SNP
  Out_result = out_func(out_GWAS = out_GWAS1, snp_exposure = temp1)
  Met_Biopsy_NAFLD[[i]] <- Out_result
}

## Harmonize data and exclude palindromic SNPs
Met_Biopsy_NAFLD_Harmonized <- list()
for (i in 1:length(Met_Biopsy_NAFLD)) {
  temp1 <- harmonise_data(data1_1e_6_clump_full[[i]], 
                          outcome_dat = Met_Biopsy_NAFLD[[i]], action = 3)
  temp1 <- temp1 %>% 
    dplyr::filter(mr_keep == TRUE)
  Met_Biopsy_NAFLD_Harmonized[[i]] <- temp1
}
  
### Perform the MR analysis
Met_to_NAFLD1 <- list()
for (i in 1:length(Met_Biopsy_NAFLD_Harmonized)) {
  Met_to_NAFLD1_mr <- mr(Met_Biopsy_NAFLD_Harmonized[[i]], method_list = c("mr_ivw_mre",
                                                                        "mr_ivw_fe",
                                                                        "mr_weighted_mode",
                                                                        "mr_wald_ratio",
                                                                        "mr_egger_regression",
                                                                        "mr_weighted_median"))
  Met_to_NAFLD1[[i]] <- generate_odds_ratios(Met_to_NAFLD1_mr)
}
Met_to_NAFLD1 <- do.call(rbind, Met_to_NAFLD1)
# Met_to_NAFLD1$pval_fdr <- p.adjust(Met_to_NAFLD1$pval, method = "fdr")
# Met_to_NAFLD1$pval_fwer <- p.adjust(Met_to_NAFLD1$pval, method = "bonferroni")

## Select FDR < 0.01 sig traits
# Met_to_NAFLD1_sig <- Met_to_NAFLD1 %>% dplyr::filter(pval_fdr < 0.01)

# write.xlsx(Met_to_NAFLD1, file = "GWAS_Results/Met_to_NAFLD_Biopsy_1E6.xlsx", rowNames = F)

## Heterogeneity test via Cochran's Q
Cochran_Q <- lapply(Met_Biopsy_NAFLD_Harmonized, mr_heterogeneity)
Cochran_Q <- do.call(rbind, Cochran_Q)
write.table(Cochran_Q, file = "GWAS_Results/Met_to_NAFLD_Biopsy_1E6_Cochran_Q.txt",
            sep = "\t", row.names = F, quote = F)

## Test if Egger intercept is significantly different from zero
Met_to_NAFLD1_egger <- lapply(Met_Biopsy_NAFLD_Harmonized, mr_heterogeneity)
Met_to_NAFLD1_egger <- do.call(rbind, Met_to_NAFLD1_egger)
write.table(Met_to_NAFLD1_egger, file = "GWAS_Results/Met_to_NAFLD_Biopsy_1E6_egger.txt",
            sep = "\t", row.names = F, quote = F)

## Convert SE to SD and perform MR-PRESSO
MR_PRESSO_Met_NAFLD1_result <- list()
for (i in 1:length(Met_Biopsy_NAFLD_Harmonized)) {
  # i = 1
  temp1 <- Met_Biopsy_NAFLD_Harmonized[[i]]
  
  if(length(temp1$SNP) > 3) {
    temp2 <- temp1[,c("SNP", "beta.outcome", "beta.exposure", "se.outcome", "se.exposure")]
    
    library(MRPRESSO)
    MR_PRESSO_Met_NAFLD1 <- mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", 
                                      SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE,
                                      DISTORTIONtest = TRUE, data = temp2,
                                      NbDistribution = 10000)
    MR_PRESSO_Met_NAFLD1_result[[i]] <- MR_PRESSO_Met_NAFLD1
  } else {
    print("No applicable to MRPRESSO")
  }
}

###### data1_5e_8_clump_full #######
data1_5e_8_clump_full <- purrr::discard(data1_5e_8_clump, ~is.null(.) == T) ## Exclude the NULL data frame

Met_to_NAFLD1_standard <- list()
for (i in 1:length(data1_5e_8_clump_full)) {
  # i = 1 
  print(i)
  temp1 = data1_5e_8_clump_full[[i]]$SNP
  Out_result = out_func(out_GWAS = out_GWAS1, snp_exposure = temp1)
  Met_to_NAFLD1_standard[[i]] <- Out_result
}

data1_5e_8_clump_full <- data1_5e_8_clump_full[setdiff(1:66, c(4, 9, 13, 44))]
Met_to_NAFLD1_standard1 <- Met_to_NAFLD1_standard[setdiff(1:66, c(4, 9, 13, 44))] ## 62 metabolites

# Met_to_NAFLD1_standard1 <- do.call(rbind, Met_to_NAFLD1_standard1)
Met_Biopsy_NAFLD_Harmonized_2 <- list()
for (i in 1:length(Met_to_NAFLD1_standard1)) {
  temp1 <- harmonise_data(data1_5e_8_clump_full[[i]], outcome_dat = Met_to_NAFLD1_standard1[[i]], action = 3)
  temp1 <- temp1 %>% 
    dplyr::filter(mr_keep == TRUE)
  if (dim(temp1)[1] >= 1) {
    Met_Biopsy_NAFLD_Harmonized_2[[i]] <- temp1
  }
}

# exclude the null 
Met_Biopsy_NAFLD_Harmonized_2 <- purrr::discard(Met_Biopsy_NAFLD_Harmonized_2, ~is.null(.) == T)

### Perform the MR analysis
Met_to_NAFLD_2 <- list()
for (i in 1:length(Met_Biopsy_NAFLD_Harmonized_2)) {
  Met_to_NAFLD2_mr <- mr(Met_Biopsy_NAFLD_Harmonized_2[[i]], method_list = c("mr_ivw_mre",
                                                                           "mr_ivw_fe",
                                                                           "mr_weighted_mode",
                                                                           "mr_wald_ratio",
                                                                           "mr_egger_regression",
                                                                           "mr_weighted_median"))
  Met_to_NAFLD_2[[i]] <- generate_odds_ratios(Met_to_NAFLD2_mr)
}
Met_to_NAFLD_2 <- do.call(rbind, Met_to_NAFLD_2)

# Met_to_NAFLD_2$pval_fdr <- p.adjust(Met_to_NAFLD_2$pval, method = "fdr")
# Met_to_NAFLD_2$pval_fwer <- p.adjust(Met_to_NAFLD_2$pval, method = "bonferroni")

# write.xlsx(Met_to_NAFLD_2, file = "GWAS_Results/Met_to_NAFLD_Biopsy_5E8.xlsx", rowNames = F)
Met_to_NAFLD_2 %>% dplyr::filter(pval_fdr < 0.05)

