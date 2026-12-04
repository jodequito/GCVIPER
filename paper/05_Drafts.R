# ==============================================================================
# 05_Drafts.R
# Spielwiese: Exploration, neue Plots, Varianten. Kein Teil der Pipeline.
# Was hier fertig wird, wandert in 04_Figures_Tables_Paper.R (bzw. 02 für Funktionen).
# ==============================================================================
source("paper/00_Setup.R")
source("paper/02_Functions_Paper.R")
suppressPackageStartupMessages({
        library(viper)
        library(ggplot2)
        library(patchwork)
})

# ---- Standard-Inputs (bei Bedarf auskommentieren) ----------------------------
dsetTall <- readRDS(FILES$TCGA)
dsetT    <- dsetTall[, dsetTall$Lauren != "eac"]
dsetA    <- readRDS(FILES$ACRG)
dsetY    <- readRDS(FILES$Yonsei)
dsetS    <- readRDS(FILES$Singapore)
regT     <- readRDS(FILES$regT)
regA     <- readRDS(FILES$regA)
paperPlots <- readRDS(FILES$paperPlots)

cohort_sizes <- c(TCGA = 420, ACRG = 300, Yonsei = 357, Singapore = 192)
myGenes      <- c("ZCCHC24", "ZEB1", "BNC2", "GRHL2", "IRF6", "HNF1A")

# ---- Entwürfe ----------------------------------------------------------------

# Aus 03 verschoben (benötigt meta_GS / meta_Cox bzw. msTOP_GS aus 04, Kapitel 3):
# meta_combined <- calculate_meta_score(meta_GS, meta_Cox, name1 = "GS", name2 = "Survival")
# plot_mr_quadrant(meta_df = msTOP_GS, name1 = "GS", name2 = "Survival",
#                  top_n_activated = 5, top_n_repressed = 5, highlight_genes = myGenes)

# Aus darft.R (Abgleich alte vs. neue TCGA-Subtypen; erledigt durch tests/compare_exprData.R)


# ZCCHC24 Tumor vs. Normal -> übernommen in 04 (Supplement Fig. S1)
