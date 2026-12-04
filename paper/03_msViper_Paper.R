# ==============================================================================
# 03_msViper_Paper.R
# msVIPER je Kohorte/Subtyp + Cox-msVIPER. Input: exprData/, ARACNe/ (aus 01). Output: VIPER/, msviper_big
# ==============================================================================
source("paper/00_Setup.R")
source("paper/02_Functions_Paper.R")


# This script performs msViper analysis
#1 TCGA classification
# load datasets
#1-------------- Chapter 1: Cohorts presentation--------------
dsetTall <- readRDS(FILES$TCGA)
dsetA <- readRDS(FILES$ACRG)
dsetY <- readRDS(FILES$Yonsei)
dsetS <- readRDS(FILES$Singapore)
library(Biobase)
library(dplyr)
# load regulon
regT <- readRDS(FILES$regT)
regA <- readRDS(FILES$regA)
#1-1 generate common clinical data and table 1 and Sankey Plot------------------
# exclude eacs from dsetT
dsetT <- dsetTall[, dsetTall$Lauren != "eac"]
dsetT_eac <- dsetTall[, dsetTall$Lauren == "eac"]
# list STAD for analysis
dset_list <- list(
        TCGA      = dsetT,
        ACRG      = dsetA,
        Yonsei    = dsetY,
        Singapore = dsetS
)
# 1. Define cohort-specific regulons matching dset_list
regulon_list <- list(
        TCGA      = regT,
        ACRG      = regA,
        Yonsei    = regT,
        Singapore = regT
)
#1-2---msVIPER for 4 dsets TCGA, ACRG, Yonsei, Singapore----------------
msVIPER_TCGA_TCGA <- run_msviper_subtypes_parallel(
                eset           = dsetT,
                subtype_col    = "subtypeTCGA",
                tf_network     = regT,
                per            = 1000,
                min_samples = 10
)

msVIPER_ACRG_TCGA <- run_msviper_subtypes_parallel(
        eset           = dsetA,
        subtype_col    = "subtypeTCGA",
        tf_network     = regA,
        per            = 1000,
        min_samples = 10
)

msVIPER_Yonsei_TCGA <- run_msviper_subtypes_parallel(
        eset           = dsetY,
        subtype_col    = "subtypeTCGA",
        tf_network     = regT,
        per            = 1000,
        min_samples = 10
)

msVIPER_Singapore_TCGA <- run_msviper_subtypes_parallel(
        eset           = dsetS,
        subtype_col    = "subtypeTCGA",
        tf_network     = regT,
        per            = 1000,
        min_samples = 10
)
# Combine msVIPER results across all four cohorts into a named list
msVIPER_TCGA_subtypes <- list(
        TCGA      = msVIPER_TCGA_TCGA,
        ACRG      = msVIPER_ACRG_TCGA,
        Yonsei    = msVIPER_Yonsei_TCGA,
        Singapore = msVIPER_Singapore_TCGA
)
# Ensure target directory exists before saving
#dir.create("paper/VIPER", recursive = TRUE, showWarnings = FALSE)
# Save combined list as RDS file
saveRDS(msVIPER_TCGA_subtypes, file = file.path(PATHS$msviper_big, "msVIPER_TCGA_subtypes.rds"))

msVIPER_TCGA_subtypes <- readRDS(file.path(PATHS$msviper_big, "msVIPER_TCGA_subtypes.rds"))
rm(msVIPER_ACRG_TCGA, msVIPER_Singapore_TCGA, msVIPER_TCGA_TCGA, msVIPER_Yonsei_TCGA)
rm(msVIPER_TCGA_subtypes)
#1-3---Cox Signature------------------------------------------------------------
library(dplyr)
library(Biobase)
library(viper)


# 2. Run gene-wise Cox regression and survival msVIPER across all cohorts
cox_viper_results <- lapply(names(dset_list), function(cohort) {
        message("Running Cox-msVIPER for: ", cohort)
        
        eset      <- dset_list[[cohort]]
        surv_data <- pData(eset)
        
        # Fit multivariable Cox proportional hazards model per gene
        cox_raw <- t(apply(
                exprs(eset),
                1,
                run_gene_cox,
                surv_data   = surv_data,
                time_col    = "OS_months",
                event_col   = "OS_Status",
                confounders = c("Age", "Sex", "AJCC")
        ))
        
        # Preserve gene symbols prior to sorting and adjust p-values (BH)
        cox_df <- as.data.frame(cox_raw) %>%
                mutate(
                        Gene      = rownames(.),
                        adj.P.Val = p.adjust(P, method = "BH")
                ) %>%
                arrange(adj.P.Val)
        
        # Extract named Z-score vector for msVIPER (excluding NAs)
        cox_df_clean <- cox_df %>% filter(!is.na(Z))
        cox_Z        <- setNames(cox_df_clean$Z, cox_df_clean$Gene)
        
        # Run survival-based master regulator analysis
        ms_cox <- msviper(
                ges        = cox_Z,
                regulon    = regulon_list[[cohort]],
                ges.filter = FALSE,
                verbose    = FALSE
        )
        
        list(
                cox_table = cox_df,
                msviper   = ms_cox
        )
})
names(cox_viper_results) <- names(dset_list)
# Extract msVIPER objects into a flat list for downstream plotting
cox_msviper_list <- lapply(cox_viper_results, `[[`, "msviper")

saveRDS(cox_msviper_list, file.path(PATHS$viper, "cox_msviper.rds"))
cox_msviper_list <- readRDS(file.path(PATHS$viper, "cox_msviper.rds"))

# 3. Meta-Analysis of Subtypes--------------------------------------------------
msVIPER_TCGA_subtypes <- readRDS(file.path(PATHS$msviper_big, "msVIPER_TCGA_subtypes.rds"))
cox_msviper_list <- readRDS(file.path(PATHS$viper, "cox_msviper.rds"))
subtypes <- c("GS", "CIN", "MSI", "EBV")
cohort_sizes <- c(TCGA = 420, ACRG = 300, Yonsei = 357, Singapore = 192)

msVIPER_by_subtypeTCGA <- setNames(lapply(subtypes, function(st) {
        Filter(Negate(is.null), lapply(msVIPER_TCGA_subtypes, `[[`, st))
}), subtypes)
saveRDS(msVIPER_by_subtypeTCGA, file = file.path(PATHS$msviper_big, "msVIPER_by_subtypeTCGA.rds"))







meta_combined <- calculate_meta_score(meta_GS, meta_Cox)
library(ggplot2)
# Plot highlighting your 6 candidate genes (or leave highlight_genes = NULL for top 10)
myGenes <- c("ZCCHC24", "ZEB1", "BNC2", "GRHL2", "IRF6", "HNF1A")
meta_combined <- calculate_meta_score(meta_GS, meta_Cox, name1 = "GS", name2 = "Survival")

# Plot Top 6 Activated + Top 6 Repressed in black font
plot_mr_quadrant(
        meta_df         = msTOP_GS,
        name1           = "GS",
        name2           = "Survival",
        top_n_activated = 5,
        top_n_repressed = 5,
        highlight_genes = myGenes
        
)





