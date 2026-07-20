#-------------------------------------------------------------------------------
#------------------Initiations- Analyse für Shanxi, Yonsei, KoreaG, Ruijin, Singapore
# Tumor vs Normal
#-------------------------------------------------------------------------------
rm(list = ls())
source("00_Generic_functions.R")
## Regulon laden
regS <- readRDS("other_cohorts/RegShanxi.rds")
msVIPER_Init_EMT <- readRDS("msViperResults/msViperInitSurvEMT.rds")

library(viper)

# ----------------------------------------------------------------------
# 1. Daten laden und vorbereiten
# ----------------------------------------------------------------------
dsetShanxi    <- readRDS("other_cohorts/GSE29272_23052026_dset.rds")
dsetYonsei    <- readRDS("other_cohorts/GSE13861_10052026_dset.rds")
dsetKoreaG    <- readRDS("other_cohorts/GSE26899_10052026_dset.rds")
dsetRuijin    <- readRDS("other_cohorts/GSE54129_09052026_dset.rds")
dsetSingapore <- readRDS("other_cohorts/GSE29998_17042026_dset.rds")

# GC in tumor umbenennen für KoreaG
pData(dsetKoreaG)$sample_type[pData(dsetKoreaG)$sample_type == "GC"] <- "tumor"


# ----------------------------------------------------------------------
# Kohorte 1: SHANXI
# ----------------------------------------------------------------------
sigInitShanxi <- rowTtest(dsetShanxi, "sample_type", "tumor", "normal")
sigInitShanxi <- (qnorm(sigInitShanxi$p.value/2, lower.tail = FALSE) * 
                          sign(sigInitShanxi$statistic))[, 1]
nmShanxi <- ttestNull(dsetShanxi, "sample_type", "tumor", "normal", per = 1000)
msInitShanxi <- msviper(sigInitShanxi, regS, nmShanxi)
summary(msInitShanxi)


# ----------------------------------------------------------------------
# Kohorte 2: YONSEI
# ----------------------------------------------------------------------
sigInitYonsei <- rowTtest(dsetYonsei, "sample_type", "tumor", "normal")
sigInitYonsei <- (qnorm(sigInitYonsei$p.value/2, lower.tail = FALSE) * 
                          sign(sigInitYonsei$statistic))[, 1]
nmYonsei <- ttestNull(dsetYonsei, "sample_type", "tumor", "normal", per = 1000)
msInitYonsei <- msviper(sigInitYonsei, regS, nmYonsei)
summary(msInitYonsei)


# ----------------------------------------------------------------------
# Kohorte 3: KOREAG
# ----------------------------------------------------------------------
sigInitKoreaG <- rowTtest(dsetKoreaG, "sample_type", "tumor", "normal")
sigInitKoreaG <- (qnorm(sigInitKoreaG$p.value/2, lower.tail = FALSE) * 
                          sign(sigInitKoreaG$statistic))[, 1]
nmKoreaG <- ttestNull(dsetKoreaG, "sample_type", "tumor", "normal", per = 1000)
msInitKoreaG <- msviper(sigInitKoreaG, regS, nmKoreaG)
summary(msInitKoreaG)


# ----------------------------------------------------------------------
# Kohorte 4: RUIJIN
# ----------------------------------------------------------------------
sigInitRuijin <- rowTtest(dsetRuijin, "sample_type", "tumor", "normal")
sigInitRuijin <- (qnorm(sigInitRuijin$p.value/2, lower.tail = FALSE) * 
                          sign(sigInitRuijin$statistic))[, 1]
nmRuijin <- ttestNull(dsetRuijin, "sample_type", "tumor", "normal", per = 1000)
msInitRuijin <- msviper(sigInitRuijin, regS, nmRuijin)
summary(msInitRuijin)


# ----------------------------------------------------------------------
# Kohorte 5: SINGAPORE
# ----------------------------------------------------------------------
sigInitSingapore <- rowTtest(dsetSingapore, "sample_type", "tumor", "normal")
sigInitSingapore <- (qnorm(sigInitSingapore$p.value/2, lower.tail = FALSE) * 
                             sign(sigInitSingapore$statistic))[, 1]
nmSingapore <- ttestNull(dsetSingapore, "sample_type", "tumor", "normal", per = 1000)
msInitSingapore <- msviper(sigInitSingapore, regS, nmSingapore)
summary(msInitSingapore)


#-------------------------------------------------------------------------------
# Vergleich der Kohorten 
#-------------------------------------------------------------------------------
# Erstellung der neuen msInit-Vergleichsliste für die 5 Kohorten
complistInit <- list(
        Shanxi    = msInitShanxi,
        Yonsei    = msInitYonsei,
        KoreaG    = msInitKoreaG,
        Singapore = msInitSingapore, 
        Ruijin    = msInitRuijin,
        ACRG_TvsN = MSVIPER_EMT_complist$tumor_vs_normal,
        MSS = msACRG_MSS,
        EMT_regA = msEMTACRG_regA,
        #EMT_regS = msEMTACRG_regS,
        MSI = msVIPER_ACRG_ACRG$MSI,
        Survival_ACRG = cox_viper_ACRG,
        Survival_TCGA = cox_viper_TCGA,
        Survival_Yonsei2 = cox_viper_Yonsei2
)
##----------Korrelation ermitteln-----------------------------------------------
# 1. Gemeinsame Regulatoren finden & Matrix erstellen
regs <- Reduce(intersect, lapply(complistInit, function(x) names(x$es$nes)))
nes_mat <- sapply(complistInit, function(x) x$es$nes[regs])
# 2. Korrelation berechnen
cor_matrix_Init <- cor(nes_mat, method = "pearson")
print(round(cor_matrix_Init, 2))
# als Flextable aufbereiten
df_Init <- data.frame(Kohorte = rownames(cor_matrix_Init), round(cor_matrix_Init, 2))
ft_Init <- theme_vanilla(autofit(flextable(df_Init)))
ft_Init

library(corrplot)
# Zeichnet nur die untere Hälfte inklusive Zahlen
corrplot(cor_matrix_Init, 
         type = "upper",        # Nur untere Hälfte anzeigen
         method = "color",      # Farbige Quadrate
         addCoef.col = "white", # Zahlenfarbe
         number.digits = 2,     # 2 Dezimalstellen
         number.cex = 0.8,
         tl.col = "black",      # Beschriftungsfarbe
         diag = FALSE)          # Blendet die Diagonale (1.00) aus, falls gewünscht

library(corrplot)
##---------PCA check------------------------------------------------------------
library(Biobase)
plot_cohort_mds(dsetRuijin, "sample_type")
plot_cohort_mds(dsetShanxi, "sample_type")
plot_cohort_mds(dsetYonsei, "sample_type")
plot_cohort_mds(dsetKoreaG, "sample_type")
plot_cohort_mds(dsetSingapore, "sample_type")

#-------------------------------------------------------------------------------
# Vergleich EMT-Survival-Initiation
#-------------------------------------------------------------------------------

complistEMT_INIT <- list(
        Shanxi    = msInitShanxi,
        Yonsei    = msInitYonsei,
        KoreaG    = msInitKoreaG,
        Ruijin    = msInitRuijin,
        Singapore = msInitSingapore,
        Surv_TCGA = cox_viper_TCGA,
        Surv_ACRG = cox_viper_ACRG,
        Surv_Yon2 = cox_viper_Yonsei2,
        EMT_ACRG = msEMTACRG_regA,
        EMT_TCGA = msVIPER_TCGA_ACRG$EMT
        )

saveRDS(complistEMT_INIT, file = "msViperResults/msViperInitSurvEMT.rds")

EMT_Init_comparison <- compare_msviper_results_simple_rank(complistEMT_INIT, min_nes = 0, fdr_cutoff = 1)
EMT_Init_comparisonHM <- EMT_Init_comparison %>%
        left_join(gene_atlas, by = "SYMBOL") %>%
        left_join(gene_mapping, by = "SYMBOL") %>%
        relocate(GENENAME, Hallmark_Pathways, .after = SYMBOL) %>%
        rowwise() %>%
        mutate(maxFDR = max(c_across(starts_with("FDR_")), na.rm = TRUE)) %>%
        ungroup() %>%
        # 1. Filter: Keine NAs in den NES-Spalten erlauben
        filter(if_all(starts_with("NES_"), ~ !is.na(.))) %>%
        # 2. Filter: Signifikanz-Filter beibehalten
        filter(maxFDR < 0.99) %>%
        arrange(Mean_Rank) %>%
        mutate(Mean_Rank1 = row_number())


View(EMT_Init_comparisonHM)
write_xlsx(EMT_Init_comparisonHM, "msViperResults/msViper_EMT_INIT1.xlsx")



