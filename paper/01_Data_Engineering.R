# ==============================================================================
# 01_Data_Engineering.R
# Rohdaten (paper/rawData/) -> harmonisierte Paper-Datensätze (paper/exprData/)
#
# Konsolidiert aus (scripts/):
#   01_TCGA_DSET_MERGE_N499.R    TCGA-Merge + Klinik-Cleaning
#   01_ACRG_DSET_Generator.R     ACRG-Expression + Metadaten
#   04_comparison_TCGA_ACRG.R    GCclassifier TCGA/ACRG   (Z. 130–244)
#   050_Prepare_other_cohorts.R  GCclassifier Singapore/Yonsei
#   10_Super_6_Classification.R  CGS-Consensus + Harmonisierung (Z. 1–150, 668–787)
#   07_BRCA_analysis.R           BRCA-ExpressionSet + Klinik (Z. 10–105, 625–676)
#
# Externe Vorstufen (siehe paper/README.md und paper/rawData/README.md):
#   E1 TCGA-Download (cBioPortal, Nature 2017)   E4 Yonsei GSE84437 (Series Matrix)
#   E2 ACRG fRMA + editierte Klinik               E5 CGS-Web-App (Jeong 2023)
#   E3 Singapore GSE15459 (CEL + Supplement)      E6 ARACNe-Regulons
#   E7 TCGA-BRCA-Download (cBioPortal)
#
# Output Magenkarzinom (9 einheitliche pData-Spalten je Kohorte):
#   Sex, AJCC, Age, OS_months, OS_Status, Lauren, subtypeACRG, subtypeTCGA, subtypeCGS
# Output BRCA:
#   Sex, AJCC, Age, OS_months, OS_Status, Histology, CancerType, subtypePAM50
# ==============================================================================

source("paper/00_Setup.R")
suppressPackageStartupMessages(library(GCclassifier))

# Zielordner; zum Testen per Umgebungsvariable umleitbar (DE_OUT_DIR)
OUT_DIR <- Sys.getenv("DE_OUT_DIR", unset = PATHS$exprData)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Schalter: TRUE = 120-Gen-Matrizen für die CGS-Web-App neu schreiben (E5)
EXPORT_CGS_INPUT <- FALSE

raw <- function(...) file.path(PATHS$raw, ...)

# ---- Hilfsfunktionen ---------------------------------------------------------

# Einheitliche ACRG-Labels
recode_acrg <- function(x) {
        dplyr::recode(as.character(x),
                      "MSS/EMT"   = "EMT",
                      "MSS/TP53+" = "MSS/TP53pos",
                      "MSS/TP53-" = "MSS/TP53neg")
}

# GCclassifier mit beiden Systemen.
#   clamp_negative: negative Expressionswerte auf 0 setzen (TCGA, Singapore)
#   TCGA-System: Proben ohne sicheren Call bekommen die Klasse mit maximaler
#   Wahrscheinlichkeit ("forced call").
classify_gc <- function(eset, clamp_negative = FALSE) {
        x <- exprs(eset)
        if (clamp_negative) x[x < 0] <- 0
        tcga_cols <- c("CIN", "EBV", "GS", "MSI")

        res_A <- classifyGC(Expr = x, method = "ACRG", idType = "SYMBOL", verbose = FALSE)
        res_T <- classifyGC(Expr = x, method = "TCGA", idType = "SYMBOL", verbose = FALSE)
        res_T <- res_T %>%
                mutate(across(all_of(tcga_cols), ~ as.numeric(sub("^<\\s*", "", .x))),
                       forced = tcga_cols[max.col(as.matrix(pick(all_of(tcga_cols))),
                                                  ties.method = "first")])

        stopifnot(identical(res_A$sample, colnames(x)),
                  identical(res_T$sample, colnames(x)))
        data.frame(sample         = colnames(x),
                   gc_ACRG        = recode_acrg(res_A$subtype),
                   gc_TCGA        = as.character(res_T$subtype),  # NA = kein sicherer Call
                   gc_TCGA_forced = res_T$forced,
                   row.names      = colnames(x))
}

# CGS-Ergebnis der Web-App einlesen und den Proben zuordnen
read_cgs <- function(file, samples) {
        cgs <- read.table(file, header = TRUE, sep = "\t")
        out <- cgs$Class[match(samples, cgs$Sample)]
        message(sprintf("  CGS %-14s fehlende Matches: %d", basename(file), sum(is.na(out))))
        out
}

# 120-Gen-Klassifikator der CGS-Web-App (Jeong et al., Mol Cancer 2023)
CGS_GENES_120 <- c(
        "ADAMDEC1", "CRYBG1", "AKR7A3", "ANXA10", "APOA2", "APOC1", "APOH", "ARID3A", "ATP10B", "BARX1",
        "GSKIP", "SYNE4", "ECRG4", "CA2", "CAV1", "CCL5", "CD2", "CD247", "CD3D", "CD40",
        "CD52", "CD8A", "CDKN2A", "CEACAM6", "CHST13", "CLDN18", "CLDN7", "CNN1", "CCN2", "CX3CL1",
        "CXCL1", "CXCL10", "CXCL12", "CXCL9", "CXCR6", "CYBB", "CCN1", "DES", "DNMT3B", "DOCK5",
        "MUCL3", "ETHE1", "FGB", "FOXF1", "FRZB", "GBP4", "GBP5", "GGH", "GKN1", "GKN2",
        "GLDC", "GUCY2C", "GZMA", "GZMB", "GZMH", "H19", "HCST", "HKDC1", "HLA-DOA", "HLA-DPA1",
        "HOXA9", "HOXC6", "IGF1", "IGSF6", "IL20RA", "IL27RA", "KRTCAP3", "LAMP3", "LCN2", "LGALS4",
        "LIPF", "MAGEA12", "MAGEA3", "METRN", "MSLN", "MSMB", "MT1G", "MUC17", "MUC5AC", "MUC6",
        "MYB", "MYH11", "MYLK", "NKG7", "NOXO1", "OLFM4", "PBX3", "PCSK1N", "PEG10", "PGA3",
        "PGC", "PKP2", "PSCA", "PTPRCAP", "QPRT", "RAC2", "PLAAT4", "RBP4", "REG1A", "S100P",
        "SALL4", "SCRG1", "SERPINB5", "SERPINH1", "SFRP1", "SGPP2", "SLC22A18", "SPARCL1", "SPP1", "SST",
        "TAGLN", "TF", "TFAP2A", "TFF1", "TGM2", "TMEM45B", "TNFRSF10A", "VIM", "VSIG1", "ZIC2")

write_cgs_input <- function(eset, file) {
        ex <- data.frame(Name = rownames(eset), exprs(eset), check.names = FALSE)
        write.table(ex[ex$Name %in% CGS_GENES_120, ], file, sep = "\t",
                    row.names = FALSE, quote = FALSE)
}

harmonised_cols <- c("Sex", "AJCC", "Age", "OS_months", "OS_Status", "Lauren",
                     "subtypeACRG", "subtypeTCGA", "subtypeCGS")

set_pdata <- function(eset, clin, cols = harmonised_cols) {
        clin <- clin[colnames(eset), cols]
        stopifnot(identical(rownames(clin), colnames(eset)))
        pData(eset) <- clin
        eset
}

# ==============================================================================
# 1. TCGA (STAD + EAC, N = 499)                                           [E1]
# ==============================================================================
message("1. TCGA")

# 1a) Expression (RSEM, cBioPortal). check.names: "TCGA-3M-AB46-01" -> "TCGA.3M.AB46.01"
df_genexp <- read.table(raw("TCGA", "RSEM-STAD-EAC-16752x499.txt"),
                        sep = "\t", header = TRUE, stringsAsFactors = FALSE)
expr_T <- as.matrix(df_genexp[, -1])
rownames(expr_T) <- df_genexp$gene
storage.mode(expr_T) <- "numeric"

# 1b) Klinik: cBioPortal (Sample + Patient) für STAD und ESCA,
#     Nature-2017-Supplement für die publizierte molekulare Klassifikation
rt <- function(f, ...) read.table(raw("TCGA", f), sep = "\t", header = TRUE,
                                  stringsAsFactors = FALSE, ...)
clinSamp <- rbind(rt("STAD_N440_cBioPortal_data_clinical_sample.txt"),
                  rt("ESCA_N182_cBioPortal_data_clinical_sample.txt", quote = ""))
clinPat  <- rbind(rt("STAD_N440_cBioPortal_data_clinical_patient.txt"),
                  rt("ESCA_N182_cBioPortal_data_clinical_patient.txt"))
clinNature <- read_excel(raw("TCGA", "Clinical_TCGA_ESCC_EAC_STAD.xlsx"))

meta_T <- data.frame(SAMPLE_ID = chartr(".", "-", colnames(expr_T))) %>%
        left_join(clinSamp,   by = "SAMPLE_ID") %>%
        left_join(clinPat,    by = "PATIENT_ID") %>%
        left_join(clinNature, by = c("PATIENT_ID" = "barcode")) %>%
        select(SAMPLE_ID, PATIENT_ID, SUBTYPE, CANCER_TYPE_DETAILED, AGE, SEX,
               AJCC_PATHOLOGIC_TUMOR_STAGE, ICD_O_3_HISTOLOGY, OS_STATUS, OS_MONTHS,
               Gastric_classification) %>%
        as.data.frame() %>%
        type.convert(as.is = TRUE) %>%
        mutate(across(where(is.character), ~ na_if(.x, "")))   # leere Felder -> NA

# 1c) Cleaning. Lauren aus ICD-O-3-Histologie bzw. Tumortyp:
#     diffus      = 8145/3 (diffuse), 8490/3 (Siegelring)
#     intestinal  = 8144/3 (intestinal), 8211/3 (tubulär), 8260/3 (papillär)
#     NOS         = 8140/3, 8255/3, 8480/3 (muzinös), Rest
#     EAC         = ESCA-Kohorte
meta_T <- meta_T %>%
        mutate(
                OS_MONTHS = as.numeric(gsub(",", ".", OS_MONTHS)),
                OS_STATUS = ifelse(OS_STATUS == "1:DECEASED", 1, 0),
                AJCC      = sub("([ABC])$", "", AJCC_PATHOLOGIC_TUMOR_STAGE),
                LAUREN    = case_when(
                        grepl("ESCA", SUBTYPE) ~ "EAC",
                        ICD_O_3_HISTOLOGY %in% c("8145/3", "8490/3") |
                                grepl("diffuse", CANCER_TYPE_DETAILED, ignore.case = TRUE) ~ "GAC Diffuse",
                        ICD_O_3_HISTOLOGY %in% c("8144/3", "8211/3", "8260/3") |
                                grepl("intestinal", CANCER_TYPE_DETAILED, ignore.case = TRUE) ~ "GAC Intestinal",
                        TRUE ~ "GAC NOS")
        )
rownames(meta_T) <- colnames(expr_T)
dsetT <- ExpressionSet(assayData = expr_T, phenoData = AnnotatedDataFrame(meta_T))
rm(df_genexp, expr_T, clinSamp, clinPat, clinNature)

# ==============================================================================
# 2. ACRG (GSE62254, N = 300)                                             [E2]
# ==============================================================================
message("2. ACRG")
dsetA <- readRDS(raw("ACRG", "ACRG_GSE62254_fRMA_Dset.rds"))  # fRMA, Gen-Symbole

meta_A <- read_excel(raw("ACRG", "ACRG_Metadata_edited.xlsx")) %>%
        mutate(
                tumor_id    = paste0("T", tumor_id),
                OS_STATUS   = case_when(
                        follow_up_status %in% c("dead_dueto_relapse", "dead_no_disease", "dead_unknown") ~ 1,
                        follow_up_status %in% c("alive_no_disease", "alive_relapse") ~ 0,
                        TRUE ~ NA_real_),
                ajcc_stage  = ifelse(ajcc_stage %in% c("I", "II", "III", "IV"), ajcc_stage, NA),
                lauren      = ifelse(lauren %in% c("intestinal", "diffuse", "mixed"), lauren, "NOS"),
                mol_subtype = recode_acrg(mol_subtype)
        )

pd_A <- pData(dsetA) %>%
        rownames_to_column("geo_id") %>%
        left_join(meta_A, by = "tumor_id") %>%
        column_to_rownames("geo_id")
stopifnot(identical(rownames(pd_A), colnames(dsetA)))
pData(dsetA) <- pd_A
rm(meta_A, pd_A)

# ==============================================================================
# 3. Singapore (GSE15459, N = 192)                                        [E3]
# ==============================================================================
message("3. Singapore")
dsetS <- readRDS(raw("Singapore", "GSE15459_17042026_dset.rds"))

# ==============================================================================
# 4. Yonsei (GSE84426 + GSE84433, N = 433; Paper: GSE84433, N = 357)       [E4]
#    GEO enthält kein AJCC-Stadium (nur pT, pN) und keine Lauren-Klassifikation.
# ==============================================================================
message("4. Yonsei")
dsetY_all <- readRDS(raw("Yonsei", "GSE84437_22052026_dset.rds"))

# ==============================================================================
# 5. Molekulare Klassifikation: GCclassifier (TCGA- und ACRG-System)
# ==============================================================================
message("5. GCclassifier")
gcT <- classify_gc(dsetT,     clamp_negative = TRUE)
gcA <- classify_gc(dsetA,     clamp_negative = FALSE)
gcS <- classify_gc(dsetS,     clamp_negative = TRUE)
gcY <- classify_gc(dsetY_all, clamp_negative = FALSE)   # auf allen 433 klassifiziert

# Regeln je Kohorte:
#   TCGA:  subtypeTCGA = publizierte Klassifikation (Nature 2017), sonst Classifier
#          subtypeACRG = Classifier
#   ACRG:  subtypeACRG = publizierter mol_subtype (Cristescu 2015)
#          subtypeTCGA = Classifier (forced)
#   Singapore/Yonsei: beide Systeme = Classifier (TCGA forced)
dsetT$subtypeTCGA <- coalesce(as.character(dsetT$Gastric_classification),
                              gcT$gc_TCGA, gcT$gc_TCGA_forced)
dsetT$subtypeACRG <- gcT$gc_ACRG
dsetA$subtypeACRG <- dsetA$mol_subtype
dsetA$subtypeTCGA <- gcA$gc_TCGA_forced
dsetS$subtypeACRG <- gcS$gc_ACRG
dsetS$subtypeTCGA <- gcS$gc_TCGA_forced
dsetY_all$subtypeACRG <- gcY$gc_ACRG
dsetY_all$subtypeTCGA <- gcY$gc_TCGA_forced

# ==============================================================================
# 6. Consensus-Klassifikation CGS1–6 (Jeong et al., Mol Cancer 2023)       [E5]
#    Die Web-App normalisiert kohortenweise -> Yonsei wurde mit allen 433 Proben
#    hochgeladen.
# ==============================================================================
message("6. CGS")
if (EXPORT_CGS_INPUT) {
        cgs_dir <- file.path(PATHS$output, "CGS_upload")
        dir.create(cgs_dir, showWarnings = FALSE)
        write_cgs_input(dsetT,     file.path(cgs_dir, "TCGA.txt"))
        write_cgs_input(dsetA,     file.path(cgs_dir, "ACRG.txt"))
        write_cgs_input(dsetS,     file.path(cgs_dir, "Sing.txt"))
        write_cgs_input(dsetY_all, file.path(cgs_dir, "Yonsei.txt"))
        stop("CGS-Inputs in ", cgs_dir, " geschrieben. Upload in die Web-App, Ergebnisse als ",
             "rawData/consensus/CGS_*.txt speichern, Schalter zurücksetzen und neu starten.")
}
dsetT$subtypeCGS     <- read_cgs(raw("consensus", "CGS_TCGA.txt"), colnames(dsetT))
dsetA$subtypeCGS     <- read_cgs(raw("consensus", "CGS_ACRG.txt"), colnames(dsetA))
dsetS$subtypeCGS     <- read_cgs(raw("consensus", "CGS_Sing.txt"), colnames(dsetS))
dsetY_all$subtypeCGS <- read_cgs(raw("consensus", "CGS_Yon.txt"),  colnames(dsetY_all))

# ==============================================================================
# 7. Harmonisierung der Klinik auf 9 gemeinsame Variablen
# ==============================================================================
message("7. Harmonisierung")

clin_T <- pData(dsetT) %>% transmute(
        Sex         = as.character(SEX),
        AJCC        = gsub("STAGE ", "", as.character(AJCC)),
        Age         = as.numeric(AGE),
        OS_months   = as.numeric(OS_MONTHS),
        OS_Status   = as.numeric(OS_STATUS),
        Lauren      = tolower(gsub("^GAC ", "", LAUREN)),   # diffuse/intestinal/nos/eac
        subtypeACRG, subtypeTCGA, subtypeCGS)

clin_A <- pData(dsetA) %>% transmute(
        Sex         = case_when(gender == "M" ~ "Male", gender == "F" ~ "Female"),
        AJCC        = as.character(ajcc_stage),
        Age         = as.numeric(age),
        OS_months   = as.numeric(OS_mo),
        OS_Status   = as.numeric(OS_STATUS),
        Lauren      = tolower(lauren),
        subtypeACRG, subtypeTCGA, subtypeCGS)

clin_S <- pData(dsetS) %>% transmute(
        Sex         = as.character(gender),
        AJCC        = as.character(as.roman(as.numeric(ajcc_stage))),
        Age         = as.numeric(age_surgery),
        OS_months   = as.numeric(os_mo),
        OS_Status   = as.numeric(os_event),
        Lauren      = tolower(lauren),
        subtypeACRG, subtypeTCGA, subtypeCGS)

# Yonsei: kein Lauren; AJCC-Stadium (vereinfacht, ohne M) aus pT/pN abgeleitet
clin_Y <- pData(dsetY_all) %>% transmute(
        Sex         = case_when(tolower(sex) == "male" ~ "Male",
                                tolower(sex) == "female" ~ "Female"),
        AJCC        = case_when(
                t_stage == "T1" & n_stage %in% c("N0", "N1")       ~ "I",
                t_stage == "T2" & n_stage == "N0"                  ~ "I",
                t_stage == "T1" & n_stage %in% c("N2", "N3")       ~ "II",
                t_stage == "T2" & n_stage %in% c("N1", "N2")       ~ "II",
                t_stage == "T3" & n_stage %in% c("N0", "N1")       ~ "II",
                t_stage == "T4" & n_stage == "N0"                  ~ "II",
                t_stage == "T2" & n_stage == "N3"                  ~ "III",
                t_stage == "T3" & n_stage %in% c("N2", "N3")       ~ "III",
                t_stage == "T4" & n_stage %in% c("N1", "N2", "N3") ~ "III"),
        Age         = as.numeric(age),
        OS_months   = as.numeric(os_time_mo),
        OS_Status   = as.numeric(os_censor),
        Lauren      = NA_character_,
        subtypeACRG, subtypeTCGA, subtypeCGS)

dsetT <- set_pdata(dsetT, clin_T)
dsetA <- set_pdata(dsetA, clin_A)
dsetS <- set_pdata(dsetS, clin_S)
dsetY <- set_pdata(dsetY_all, clin_Y)[, dsetY_all$geo_accession == "GSE84433"]

# ==============================================================================
# 8. TCGA-BRCA (N = 1082) – Cross-Cancer-Vergleich (Fig. 7)                [E7]
# ==============================================================================
message("8. BRCA")
expr_B <- as.matrix(read.delim(raw("BRCA", "RSEM-BRCA-20518x1082.txt"), row.names = 1))
colnames(expr_B) <- gsub("\\.", "-", colnames(expr_B))

clin_B <- read.delim(raw("BRCA", "BRCA_Clinical_N1082.tsv"), row.names = 1)
rownames(clin_B) <- gsub("\\.", "-", rownames(clin_B))
stage_B <- clin_B$Neoplasm.Disease.Stage.American.Joint.Committee.on.Cancer.Code
clin_B <- clin_B %>% transmute(
        Sex          = as.character(Sex),
        AJCC         = case_when(grepl("IV",  stage_B) ~ "IV",
                                 grepl("III", stage_B) ~ "III",
                                 grepl("II",  stage_B) ~ "II",
                                 grepl("I",   stage_B) ~ "I"),
        Age          = floor(abs(Birth.from.Initial.Pathologic.Diagnosis.Date) / 365.25),
        OS_months    = as.numeric(Overall.Survival..Months.),
        OS_Status    = as.numeric(substr(Overall.Survival.Status, 1, 1)),
        Histology    = as.character(Oncotree.Code),                # IDC, ILC, ...
        CancerType   = ifelse(Cancer.Type.Detailed == "Invasive Breast Carcinoma",
                              "Breast Invasive Carcinoma (NOS)", Cancer.Type.Detailed),
        subtypePAM50 = na_if(gsub("^BRCA_", "", Subtype), ""))

common_B <- intersect(colnames(expr_B), rownames(clin_B))
dsetBRCA <- ExpressionSet(assayData = expr_B[, common_B],
                          phenoData = AnnotatedDataFrame(clin_B[common_B, ]))
rm(expr_B, clin_B, stage_B, common_B)

# ==============================================================================
# 9. Qualitätskontrolle
# ==============================================================================
message("9. QC")
dset_list <- list(TCGA = dsetT, ACRG = dsetA, Yonsei = dsetY, Singapore = dsetS)
expected_n <- c(TCGA = 499, ACRG = 300, Yonsei = 357, Singapore = 192)
stopifnot(sapply(dset_list, ncol) == expected_n[names(dset_list)],
          ncol(dsetBRCA) == 1082)

valid <- list(subtypeTCGA = c("CIN", "EBV", "GS", "MSI"),
              subtypeACRG = c("EMT", "MSI", "MSS/TP53neg", "MSS/TP53pos"),
              subtypeCGS  = paste0("CGS", 1:6))
for (coh in names(dset_list)) {
        pd <- pData(dset_list[[coh]])
        for (v in names(valid)) {
                bad <- setdiff(unique(pd[[v]]), valid[[v]])
                if (length(bad)) stop(coh, ": unerwartete Werte in ", v, ": ", toString(bad))
        }
}

qc_counts <- bind_rows(lapply(names(dset_list), function(coh) {
        pData(dset_list[[coh]]) %>%
                select(Lauren, AJCC, subtypeACRG, subtypeTCGA, subtypeCGS) %>%
                pivot_longer(everything(), names_to = "Variable", values_to = "Level") %>%
                count(Variable, Level) %>%
                mutate(Cohort = coh)
})) %>%
        pivot_wider(names_from = Cohort, values_from = n, values_fill = 0)
print(as.data.frame(qc_counts))
write.csv(qc_counts, file.path(PATHS$output, "01_QC_subtype_counts.csv"), row.names = FALSE)
print(table(PAM50 = dsetBRCA$subtypePAM50, Histology = dsetBRCA$Histology, useNA = "ifany"))

# ==============================================================================
# 10. Export
# ==============================================================================
message("10. Export nach ", OUT_DIR)
saveRDS(dsetT,    file.path(OUT_DIR, basename(FILES$TCGA)))
saveRDS(dsetA,    file.path(OUT_DIR, basename(FILES$ACRG)))
saveRDS(dsetY,    file.path(OUT_DIR, basename(FILES$Yonsei)))
saveRDS(dsetS,    file.path(OUT_DIR, basename(FILES$Singapore)))
saveRDS(dsetBRCA, file.path(OUT_DIR, basename(FILES$BRCA)))

writeLines(capture.output(sessionInfo()),
           file.path(PATHS$output, "01_sessionInfo.txt"))
message("Fertig.")
