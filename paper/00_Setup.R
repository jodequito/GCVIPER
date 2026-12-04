# ==============================================================================
# 00_Setup.R
# Gemeinsames Setup für alle Paper-Skripte (01–05)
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
        raw         = "paper/rawData",              # Rohdaten / externe Eingaben (nicht in Git)
        exprData    = "paper/exprData",             # Output 01: Paper-Datensätze
        viper       = "paper/VIPER",                # Output 03: kleine msVIPER-Objekte
        output      = "paper/output",               # Abbildungen, Tabellen, paperPlots.rds, Logs
        # Große msVIPER-Objekte (mehrere GB) liegen außerhalb von OneDrive.
        # Überschreibbar per Umgebungsvariable MSVIPER_BIG.
        msviper_big = Sys.getenv("MSVIPER_BIG", unset = "C:/msVIPER_Big")
)
for (p in c("exprData", "viper", "output")) {
        dir.create(PATHS[[p]], recursive = TRUE, showWarnings = FALSE)
}

FILES <- list(
        # Paper-Datensätze (Output von 01)
        TCGA       = file.path(PATHS$exprData, "dsetTCGA_subtypes_N499.rds"),
        ACRG       = file.path(PATHS$exprData, "dsetACRG_subtypes_N300.rds"),
        Yonsei     = file.path(PATHS$exprData, "dsetYonsei_subtypes_N357_GSE84433.rds"),
        Singapore  = file.path(PATHS$exprData, "dsetSing_subtypes_N192_GSE15459.rds"),
        BRCA       = file.path(PATHS$exprData, "dsetBRCA_N1082.rds"),
        # ARACNe-Regulons (extern erzeugt, E6)
        regT       = file.path(PATHS$raw, "regulons", "TCGA_N499_TF_network.rds"),
        regA       = file.path(PATHS$raw, "regulons", "ACRG_N300_TF_network.rds"),
        regBRCA    = file.path(PATHS$raw, "regulons", "BRCA_N1082_TF_network.rds"),
        # Zelllinien (CCLE, 52 STAD/EAC-Linien, CGS-klassifiziert) – Fig. 4
        CCLE       = file.path(PATHS$raw, "cells", "dsetCCLC_CGS_classified.rds"),
        # Signaturen
        tan2014    = file.path(PATHS$raw, "signatures", "Tan_2014_Epi_Mes.txt"),
        # msVIPER (Output von 03)
        msviper_TCGA_subtypes = file.path(PATHS$msviper_big, "msVIPER_TCGA_subtypes.rds"),
        msviper_by_subtype    = file.path(PATHS$msviper_big, "msVIPER_by_subtypeTCGA.rds"),
        msviper_BRCA          = file.path(PATHS$msviper_big, "msVIPER_BRCA.rds"),
        cox_msviper           = file.path(PATHS$viper, "cox_msviper.rds"),
        # Abbildungen (Output von 04)
        paperPlots = file.path(PATHS$output, "paperPlots.rds")
)

# ---- Globale Optionen --------------------------------------------------------
SEED <- 1234
set.seed(SEED)
options(stringsAsFactors = FALSE, scipen = 999)
