#Survival_Analyse
# this script performs survival analysis for different datasets
# 1) load data and functions
source("scripts/00_Generic_functions.R")
dsetT <- readRDS("data/TCGA/TCGA_DSET_CLEAN.rds")
dsetA <- readRDS("data/ACRG/ACRG_EXPR_META.rds")
dsetSing2 <- readRDS("data/other_cohorts/dsetSing2_GC_GSE15459.rds")
dsetYonsei2 <- readRDS("data/other_cohorts/dsetYonsei2_GC_GSE84437.rds")
regT <- readRDS("data/regulons/TCGA_N499_TF_network.rds")
regA <- readRDS("data/regulons/ACRG_N300_TF_network.rds")

#2.1) run cox regression for TCGA dataset
cox_TCGA_st <- run_cox_analysis(dsetT, 
                                     confounders = c("AGE", "SEX", "AJCC",
                                                     "subtypeTCGA"),
                                     time_col = "OS_MONTHS", 
                                     event_col = "OS_STATUS")

cox_viper_TCGA_st <- msviper(ges = cox_TCGA_st$z_scores, 
                             regulon = regT, 
                             ges.filter = FALSE)
#2.2) run cox regression for ACRG dataset
cox_ACRG_st <- run_cox_analysis(dsetA, 
                                     confounders = c("age", "gender", "ajcc_stage",
                                                     "subtypeTCGA"),
                                     time_col = "OS_mo", 
                                     event_col = "OS_STATUS")

cox_viper_ACRG_st <- msviper(ges = cox_ACRG_st$z_scores, 
                             regulon = regA, 
                             ges.filter = FALSE)

#2.3) run cox regression for Yonsei dataset
cox_Yonsei2_st <- run_cox_analysis(dsetYonsei2, 
                                     confounders = c("age", "sex", "n_stage",
                                                     "subtypeTCGA"),
                                     time_col = "os_time_mo", 
                                     event_col = "os_censor")
cox_viper_Yonsei2_st <- msviper(ges = cox_Yonsei2_st$z_scores, 
                             regulon = regT, 
                             ges.filter = FALSE)

#2.4) run cox regression for Sing 2 dataset
cox_Sing2_st <- run_cox_analysis(dsetSing2, 
                                     confounders = c("age_surgery", "gender", "ajcc_stage",
                                                     "subtypeTCGA"),
                                     time_col = "os_mo", 
                                     event_col = "os_event")

cox_viper_Sing2_st <- msviper(ges = cox_Sing2_st$z_scores, 
                             regulon = regA, 
                             ges.filter = FALSE)

# 3) Combine the results of the different cohorts using Stouffer's method

msSurvival <- list("ACRG" = cox_viper_ACRG_st, 
                   "TCGA" = cox_viper_TCGA_st, 
                   "Sing2" = cox_viper_Sing2_st,
                   "Yonsei2" = cox_viper_Yonsei2_st
                  )

cohort_sizes <- c("ACRG" = ncol(exprs(dsetA)), 
                  "TCGA" = ncol(exprs(dsetT)), 
                  "Sing2" = ncol(exprs(dsetSing2)),
                  "Yonsei2" = ncol(exprs(dsetYonsei2))
                 )
cohort_sizes

msSummary_Surv_st <- combine_msviper_stouffer_final(msSurvival, 
                                                 cohort_sizes = cohort_sizes, 
                                                 min_cohorts = 3)

write_rds(msSurvival, "results/msViperResults/msSurvivalst.rds")



#View(msSummary_MSI)
## Kombiniere mit Survival Analyse
top_MSI_Surv_check <- calculate_meta_score(
        table1 = msSummary_MSI,
        table2 = msSummary_Surv_check,
        name1 = "MSI",
        name2 = "Survival",
        fdr_cutoff = 0.1
)
#View(top_MSI_Surv_check)
# 1. Plot für MSI vs Survival erzeugen
p_msi <- plot_meta_scatter_4q(top_MSI_Surv_check, top_n = 5)
print(p_msi)
