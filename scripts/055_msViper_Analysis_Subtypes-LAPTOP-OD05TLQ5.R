# Subtypen-Analyse
# this script takes the msVIPER results as input and proceeds a meta analysis
# for the different subtypes (CIN, MSI, EBV, GS) and survival analysis.


# 1) Gene-stem data------------------------------------------
library(Biobase)
gene_atlas <- readRDS("Data/gene_atlas.rds")
gene_mapping <- readRDS("Data/gene_mapping.rds")
gene_sets <- readRDS("Data/gene_sets.rds")

#2)-------------------Load Data for subtype Analysis------------
msVIPER_TCGA_TCGA <- readRDS("results/msViperResults/msVIPER_TCGA_TCGA.RDS")
msVIPER_Yonsei2_TCGA <- readRDS("results/msViperResults/msVIPER_Yonsei2_TCGA.rds")
msVIPER_Sing2_TCGA <- readRDS("results/msViperResults/msVIPER_Sing2_TCGA.RDS")
msVIPER_ACRG_TCGA <- readRDS("results/msViperResults/msVIPER_ACRG_TCGA.RDS")
msSurvival <- readRDS("results/msViperResults/msSurvival.RDS")
msSurvivalst <- readRDS("results/msViperResults/msSurvivalst.RDS")
#3) Load Data for subtype Analysis

msGS <- list(ACRG=msVIPER_ACRG_TCGA$GS, 
             TCGA=msVIPER_TCGA_TCGA$GS,
             Sing2=msVIPER_Sing2_TCGA$GS, 
             Yonsei2=msVIPER_Yonsei2_TCGA$GS 
             )
# CIN Subtype Analysis
msCIN <- list(ACRG=msVIPER_ACRG_TCGA$CIN, 
              TCGA=msVIPER_TCGA_TCGA$CIN,
              Sing2=msVIPER_Sing2_TCGA$CIN, 
              Yonsei2=msVIPER_Yonsei2_TCGA$CIN
)

# MSI Subtype Analysis
msMSI <- list(ACRG=msVIPER_ACRG_TCGA$MSI, 
              TCGA=msVIPER_TCGA_TCGA$MSI,
              Sing2=msVIPER_Sing2_TCGA$MSI, 
              Yonsei2=msVIPER_Yonsei2_TCGA$MSI
)

# EBV Subtype Analysis
msEBV <- list(ACRG=msVIPER_ACRG_TCGA$EBV, 
              TCGA=msVIPER_TCGA_TCGA$EBV,
              #Sing2=msVIPER_Sing2_TCGA$EBV, #no EBV match for this cohort
              Yonsei2=msVIPER_Yonsei2_TCGA$EBV
)

cohort_sizes <- c(ACRG = 300, TCGA = 499, Sing2 = 192, Yonsei2 = 433)
#---------------------------Survival-Analyse / Summary-------------------------
# standard ist stratified survival analysis, but we can also use the unstratified 
#survival analysis

msSummary_Surv <- combine_msviper_stouffer_final(msSurvivalst, 
                                                 cohort_sizes = cohort_sizes, 
                                                 min_cohorts = 3)

# ---------------------------GS-Analyse----------------------------------------
msSummary_GS <- combine_msviper_stouffer_final(msGS, 
                                         cohort_sizes = cohort_sizes, 
                                         min_cohorts = 3)
head(msSummary_GS)
## Kombiniere mit Survival Analyse
top_GS_Surv <- calculate_meta_score(
        table1 = msSummary_GS, 
        table2 = msSummary_Surv, 
        name1 = "GS", 
        name2 = "Survival", 
        fdr_cutoff = 0.05
)
# 1. Plot für GS vs Survival erzeugen
p_gs <- plot_meta_scatter(top_GS_Surv, top_n = 10)
print(p_gs)

View(top_GS_Surv)
#---------------------------CIN-Analyse----------------------------------------
msSummary_CIN <- combine_msviper_stouffer_final(msCIN,
                                         cohort_sizes = cohort_sizes,
                                         min_cohorts = 3)
View(msSummary_CIN)
## Kombiniere mit Survival Analyse
top_CIN_Surv <- calculate_meta_score(
        table1 = msSummary_CIN,
        table2 = msSummary_Surv,
        name1 = "CIN",
        name2 = "Survival",
        fdr_cutoff = 0.05
)
View(top_CIN_Surv)      
# 1. Plot für CIN vs Survival erzeugen
p_cin <- plot_meta_scatter(top_CIN_Surv, top_n = 10)
print(p_cin)

#---------------------------MSI-Analyse----------------------------------------
msSummary_MSI <- combine_msviper_stouffer_final(msMSI,
                                         cohort_sizes = cohort_sizes,
                                         min_cohorts = 3)
View(msSummary_MSI)
## Kombiniere mit Survival Analyse
top_MSI_Surv <- calculate_meta_score(
        table1 = msSummary_MSI,
        table2 = msSummary_Surv,
        name1 = "MSI",
        name2 = "Survival",
        fdr_cutoff = 0.1
)
View(top_MSI_Surv)
# 1. Plot für MSI vs Survival erzeugen
p_msi <- plot_meta_scatter_4q(top_MSI_Surv, top_n = 5)
print(p_msi)

#-------------------------EBV-Analyse----------------------------------------
msSummary_EBV <- combine_msviper_stouffer_final(msEBV,
                                         cohort_sizes = cohort_sizes,
                                         min_cohorts = 2)  
top_EBV_Surv <- calculate_meta_score(
        table1 = msSummary_EBV,
        table2 = msSummary_Surv,
        name1 = "EBV",
        name2 = "Survival",
        fdr_cutoff = 0.1
)
view(top_EBV_Surv)
# 1. Plot für EBV vs Survival erzeugen
p_ebv <- plot_meta_scatter_4q(top_EBV_Surv, top_n = 5)
print(p_ebv)

#---------------------------Export der Ergebnisse----------------------------------------
export_list <- list(
        msSummary_Surv = msSummary_Surv,
        msSummary_GS = msSummary_GS,
        msSummary_CIN = msSummary_CIN,
        msSummary_MSI = msSummary_MSI,
        msSummary_EBV = msSummary_EBV,
        top_GS_Surv = top_GS_Surv,
        top_CIN_Surv = top_CIN_Surv,
        top_MSI_Surv = top_MSI_Surv,
        top_EBV_Surv = top_EBV_Surv
)
saveRDS(export_list, file = "results/msViperResults/msViper_Analysis_Subtypes_TCGAst.rds")
library(openxlsx)
library(ggplot2)

excel_path <- "results/msViperResults/msViper_Analysis_Subtypes_TCGAst.xlsx"
write.xlsx(export_list, file = excel_path, overwrite = TRUE)
# Plots exportieren
plot_list <- list(
        p_gs = p_gs,
        p_cin = p_cin,
        p_msi = p_msi,
        p_ebv = p_ebv
)
pdf("results/msViperResults/msViper_Analysis_Subtypes_TCGA_Plotsst.pdf", width = 8, height = 6)
for (plot_name in names(plot_list)) {
        print(plot_list[[plot_name]])
}
dev.off()

#------------------Analyse der Initiation Profile-------------------------------
#Welche Proteine steuern Subtypisierung und Initiation (Tumor vs. normal)?
#-------------------------------------------------------------------------------

msViperInitSurv <- readRDS("msViperResults/msViperInitSurvEMT.rds")
names(msViperInitSurv)
msInit <- list(
        Shanxi = msViperInitSurv$Shanxi,
        Yonsei1 = msViperInitSurv$Yonsei,
        KoreaG = msViperInitSurv$KoreaG,
        Sing1 = msViperInitSurv$Sing
        #,Ruijin = msViperInitSurv$Ruijin
        )
rm(msViperInitSurv)
cohort_sizes_init <- c(Shanxi = 268, Yonsei1 = 90, KoreaG = 108, Sing1 = 99)#, Ruijin = 132)
cohort_sizes_init
names(msInit)
msSummary_Initiation <- combine_msviper_stouffer_final(msInit, 
                                                 cohort_sizes = cohort_sizes_init, 
                                                 min_cohorts = 2)

# ==============================================================================
# META-SCORE ANALYSE FÜR ALLE MAGENKREBS-SUBTYPEN
# ==============================================================================
# Parameter-Setup
fdr_thresh <- 0.1
top_n_plot <- 5

# ------------------------------------------------------------------------------
# 1. CHROMOSOMAL INSTABILITY SUBTYP (CIN)
# ------------------------------------------------------------------------------
top_CIN_Init <- calculate_meta_score(
        table1 = msSummary_CIN,
        table2 = msSummary_Initiation,
        name1 = "CIN",
        name2 = "Tumor-vs-Normal",
        fdr_cutoff = fdr_thresh
)
View(top_CIN_Init)

p_CIN_Init <- plot_meta_scatter_4q(top_CIN_Init, top_n = top_n_plot)
print(p_CIN_Init)


# ------------------------------------------------------------------------------
# 2. MICROSATELLITE INSTABILITY SUBTYP (MSI)
# ------------------------------------------------------------------------------
top_MSI_Init <- calculate_meta_score(
        table1 = msSummary_MSI,
        table2 = msSummary_Initiation,
        name1 = "MSI",
        name2 = "Tumor-vs-Normal",
        fdr_cutoff = fdr_thresh
)
View(top_MSI_Init)

p_MSI_Init <- plot_meta_scatter_4q(top_MSI_Init, top_n = top_n_plot)
print(p_MSI_Init)


# ------------------------------------------------------------------------------
# 3. EPSTEIN-BARR-VIRUS SUBTYP (EBV)
# ------------------------------------------------------------------------------
top_EBV_Init <- calculate_meta_score(
        table1 = msSummary_EBV,
        table2 = msSummary_Initiation,
        name1 = "EBV",
        name2 = "Tumor-vs-Normal",
        fdr_cutoff = fdr_thresh
)
View(top_EBV_Init)

p_EBV_Init <- plot_meta_scatter_4q(top_EBV_Init, top_n = top_n_plot)
print(p_EBV_Init)


# ------------------------------------------------------------------------------
# 4. GENOMICALLY STABLE SUBTYP (GS)
# ------------------------------------------------------------------------------
top_GS_Init <- calculate_meta_score(
        table1 = msSummary_GS,
        table2 = msSummary_Initiation,
        name1 = "GS",
        name2 = "Tumor-vs-Normal",
        fdr_cutoff = fdr_thresh
)
View(top_GS_Init)

p_GS_Init <- plot_meta_scatter_4q(top_GS_Init, top_n = top_n_plot)
print(p_GS_Init)


# ==============================================================================
# EXPORT DER INITIATIONS-ANALYSEN (TUMOR-VS-NORMAL SUBTYPEN)
# ==============================================================================
library(openxlsx)
library(ggplot2)

# 1. Daten-Liste für RDS und Excel zusammenstellen
export_list_init <- list(
        msSummary_Initiation = msSummary_Initiation,
        msSummary_GS         = msSummary_GS,
        msSummary_CIN         = msSummary_CIN,
        msSummary_MSI         = msSummary_MSI,
        msSummary_EBV         = msSummary_EBV,
        top_GS_Init          = top_GS_Init,
        top_CIN_Init         = top_CIN_Init,
        top_MSI_Init         = top_MSI_Init,
        top_EBV_Init         = top_EBV_Init
)

# Ordnerstruktur sicherstellen (falls noch nicht vorhanden)
#dir.create("msViperResults", showWarnings = FALSE)

# 2. Als R-Objekt (RDS) abspeichern
rm(rds_path_init)
saveRDS(export_list_init, file = "msViperResults/msViper_Analysis_Subtypes_Init_TCGA.rds")

# 3. Als Excel-Tabelle für den Paper-Anhang exportieren

write.xlsx(export_list_init, file = "msViperResults/msViper_Analysis_Subtypes_Init_TCGA.xlsx", 
           overwrite = TRUE)

# 4. Multi-Page-PDF für die 4-Quadranten-Plots generieren
plot_list_init <- list(
        p_GS_Init  = p_GS_Init,
        p_CIN_Init = p_CIN_Init,
        p_MSI_Init = p_MSI_Init,
        p_EBV_Init = p_EBV_Init
)

pdf("msViperResults/msViper_Analysis_Subtypes_Init_TCGA_Plots.pdf", width = 8, height = 6)
for (plot_name in names(plot_list_init)) {
        print(plot_list_init[[plot_name]])
}
dev.off()

cat("\n--- EXPORT ERFOLGREICH ---")
cat("\nExcel & RDS gespeichert in: msViperResults/")


