#Survival_Analyse

cox_TCGA_st <- run_cox_analysis(dsetT, 
                                     confounders = c("AGE", "SEX", "AJCC",
                                                     "subtypeACRG"),
                                     time_col = "OS_MONTHS", 
                                     event_col = "OS_STATUS")
regT <- readRDS("TF_network_TCGA.rds")
library(viper)
cox_viper_TCGA_st <- msviper(ges = cox_results_TCGA_st$z_scores, 
                             regulon = regT, 
                             ges.filter = FALSE)


msSurvival$TCGA <- cox_viper_TCGA_st
msSurvival$ACRG <- cox_viper_TCGA_st
msSurvival$Yonsei2 <- cox_viper_TCGA_st
msSurvival$Sing2 <- cox_viper_TCGA_st

msSummary_Surv_check <- combine_msviper_stouffer_final(msSurvival, 
                                                 cohort_sizes = cohort_sizes, 
                                                 min_cohorts = 3)
View(msSummary_Surv_check)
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
