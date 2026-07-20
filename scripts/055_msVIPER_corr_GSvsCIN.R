# ==============================================================================
# 1. DATENVORBEREITUNG & PACKAGES
# ==============================================================================
library(Biobase)
library(viper)
library(dplyr)

dsetT <- readRDS("TCGA_DSET_CLEAN.rds")
pData(dsetT) <- as.data.frame(pData(dsetT))

# Subsets erstellen
dsetT_CIN <- dsetT[, dsetT$subtypeTCGA == "CIN"]
dsetT_GS  <- dsetT[, dsetT$subtypeTCGA == "GS"]

table(dsetT_GS$subtypeTCGA)

# ==============================================================================
# 2. ANALYSEN AUSFÜHREN
# ==============================================================================

# --- A) CIN Subtyp ---
cox_results_TCGA_CIN_only <- run_cox_analysis(dsetT_CIN, # KORRIGIERT: dsetT_CIN statt dsetT
                                              confounders = c("AGE", "SEX", "AJCC"),
                                              time_col = "OS_MONTHS", 
                                              event_col = "OS_STATUS")

cox_viper_TCGA_CIN <- msviper(ges = cox_results_TCGA_CIN_only$z_scores, 
                              regulon = regT, 
                              ges.filter = FALSE)

# --- B) GS Subtyp ---
cox_results_TCGA_GS_only <- run_cox_analysis(dsetT_GS, 
                                             confounders = c("AGE", "SEX", "AJCC"),
                                             time_col = "OS_MONTHS", 
                                             event_col = "OS_STATUS")

cox_viper_TCGA_GS <- msviper(ges = cox_results_TCGA_GS_only$z_scores, 
                             regulon = regT, 
                             ges.filter = FALSE)

# --- C) Overall (Ohne Subtyp-Korrektur) ---
cox_results_TCGA_all <- run_cox_analysis(dsetT, 
                                         confounders = c("AGE", "SEX", "AJCC"),
                                         time_col = "OS_MONTHS", 
                                         event_col = "OS_STATUS")

cox_viper_TCGA_all <- msviper(ges = cox_results_TCGA_all$z_scores, 
                              regulon = regT, 
                              ges.filter = FALSE)

# --- D) Overall mit Subtyp-Korrektur ---
cox_results_TCGA_st <- run_cox_analysis(dsetT, 
                                        confounders = c("AGE", "SEX", "AJCC", "subtypeTCGA"), # KORRIGIERT: Anführungszeichen gesetzt
                                        time_col = "OS_MONTHS", 
                                        event_col = "OS_STATUS")

cox_viper_TCGA_st <- msviper(ges = cox_results_TCGA_st$z_scores, 
                             regulon = regT, 
                             ges.filter = FALSE)


# ==============================================================================
# 3. ERGEBNISSE IN LISTEN SAMMELN
# ==============================================================================

# Liste der Cox-Ergebnisse
cox_results_list <- list(
        CIN_only     = cox_results_TCGA_CIN_only,
        GS_only      = cox_results_TCGA_GS_only,
        Overall      = cox_results_TCGA_all,
        Stratified   = cox_results_TCGA_st
)

# Liste der VIPER-Ergebnisse
cox_viper_results_list <- list(
        CIN_only     = cox_viper_TCGA_CIN,
        GS_only      = cox_viper_TCGA_GS,
        Overall      = cox_viper_TCGA_all,
        Stratified   = cox_viper_TCGA_st
)
saveRDS(cox_viper_results_list, "msViperResults/cox_viper_TCGA.RDS")
cor(cox_viper_results_list$CIN_only$signature[,1], cox_viper_results_list$Overall$signature[,1])
cor(cox_viper_results_list$CIN_only$es$nes, cox_viper_results_list$Overall$es$nes)
cox_viper_results_list$
