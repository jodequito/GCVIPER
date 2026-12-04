# ==============================================================================
# 00_Setup.R
# Gemeinsames Setup für alle Paper-Skripte (01–04)
#
# Aufruf am Anfang jedes Skripts:  source("paper/00_Setup.R")
# Arbeitsverzeichnis = Projekt-Root (Ordner mit GC_Analysis.Rproj)
# ==============================================================================

if (!file.exists("GC_Analysis.Rproj")) {
        stop("Bitte das Arbeitsverzeichnis auf den Projekt-Root setzen ",
             "(Ordner mit GC_Analysis.Rproj), z. B. durch Öffnen des RStudio-Projekts.")
}

# ---- Pakete ------------------------------------------------------------------
# Einmalige Installation (nicht automatisch ausführen):
#   install.packages(c("BiocManager", "remotes", "tidyverse", "readxl", "writexl"))
#   BiocManager::install(c("Biobase", "viper", "impute", "AnnotationDbi", "org.Hs.eg.db"))
#   remotes::install_github("Ronlee12355/GCclassifier", build_vignettes = FALSE)  # getestet mit v0.1.1
#   BiocManager::install("GEOquery")   # nur für optionalen GEO-Download in 01

suppressPackageStartupMessages({
        library(Biobase)
        library(dplyr)
        library(tidyr)
        library(tibble)
        library(forcats)
        library(readxl)
})

# ---- Pfade -------------------------------------------------------------------
PATHS <- list(
        data        = "data",                       # Rohdaten / externe Eingaben
        paper       = "paper",
        exprData    = "paper/exprData",             # Output 01: Paper-Datensätze
        aracne      = "paper/ARACNe",               # Output 01: Regulons
        viper       = "paper/VIPER",                # Output 03: kleine msVIPER-Objekte
        output      = "paper/output",               # Abbildungen, Tabellen, paperPlots.rds, Logs
        # Große msVIPER-Objekte (mehrere GB) liegen außerhalb von OneDrive.
        # Überschreibbar per Umgebungsvariable MSVIPER_BIG.
        msviper_big = Sys.getenv("MSVIPER_BIG", unset = "C:/msVIPER_Big")
)
for (p in c("exprData", "aracne", "viper", "output")) {
        dir.create(PATHS[[p]], recursive = TRUE, showWarnings = FALSE)
}

# Namen der vier Paper-Datensätze (Output von 01, Input von 03/04)
FILES <- list(
        TCGA      = file.path(PATHS$exprData, "dsetTCGA_subtypes_N499.rds"),
        ACRG      = file.path(PATHS$exprData, "dsetACRG_subtypes_N300.rds"),
        Yonsei    = file.path(PATHS$exprData, "dsetYonsei_subtypes_N357_GSE84433.rds"),
        Singapore = file.path(PATHS$exprData, "dsetSing_subtypes_N192_GSE15459.rds"),
        regT      = file.path(PATHS$aracne,   "TCGA_N499_TF_network.rds"),
        regA      = file.path(PATHS$aracne,   "ACRG_N300_TF_network.rds"),
        paperPlots = file.path(PATHS$output,  "paperPlots.rds")
)

# ---- Globale Optionen --------------------------------------------------------
SEED <- 1234
set.seed(SEED)
options(stringsAsFactors = FALSE, scipen = 999)
