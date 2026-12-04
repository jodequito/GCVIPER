# ==============================================================================
# 01_Data_Engineering.R
# Rohdaten (data/) -> vier harmonisierte Paper-Datensätze (paper/exprData/)
#                  -> ARACNe-Regulons (paper/ARACNe/)
#
# Konsolidiert aus (scripts/):
#   01_TCGA_DSET_MERGE_N499.R    TCGA-Merge + Klinik-Cleaning
#   01_ACRG_DSET_Generator.R     ACRG-Expression + Metadaten
#   04_comparison_TCGA_ACRG.R    GCclassifier TCGA/ACRG   (Z. 130–244)
#   050_Prepare_other_cohorts.R  GCclassifier Singapore/Yonsei
#   10_Super_6_Classification.R  CGS-Consensus + Harmonisierung (Z. 1–150, 668–787)
#
# Externe Vorstufen (nicht in diesem Skript, siehe paper/README.md):
#   E1  TCGA RSEM-Matrix + cBioPortal-Klinik + Nature-2017-Tabelle (Download)
#   E2  ACRG GSE62254: fRMA-Normalisierung der CEL-Files -> ACRG_GSE62254_fRMA_Dset.rds
#       ACRG_Metadata_edited.xlsx (manuell bearbeitete Klinik)
#   E3  Singapore GSE15459: CEL-Normalisierung + Klinik-Supplement -> GSE15459_17042026_dset.rds
#   E4  Yonsei GSE84437: Series Matrix -> GSE84437_22052026_dset.rds (optional: Abschnitt 4b)
#   E5  CGS-Klassifikation (Jeong et al., Mol Cancer 2023) über die Web-App -> CGS_*.txt
#   E6  ARACNe-Netzwerkinferenz -> data/regulons/*_TF_network.rds
#
# Output (9 einheitliche pData-Spalten je Kohorte):
#   Sex, AJCC, Age, OS_months, OS_Status, Lauren, subtypeACRG, subtypeTCGA, subtypeCGS
# ==============================================================================

source("paper/00_Setup.R")
library(GCclassifier)

# Zielordner; zum Testen per Umgebungsvariable umleitbar (DE_OUT_DIR)
OUT_DIR <- Sys.getenv("DE_OUT_DIR", unset = PATHS$exprData)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Schalter
EXPORT_CGS_INPUT   <- FALSE  # TRUE: 120-Gen-Matrizen für die CGS-Web-App neu schreiben (E5)
REBUILD_YONSEI_GEO <- as.logical(Sys.getenv("REBUILD_YONSEI_GEO", "FALSE"))  # TRUE: Yonsei aus GEO neu bauen (4b)

din <- function(...) file.path(PATHS$data, ...)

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
#   TCGA-System: Proben ohne Call (Posterior < Schwelle) bekommen die Klasse
#   mit maximaler Wahrscheinlichkeit ("forced call").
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
        data.frame(sample           = colnames(x),
                   gc_ACRG          = recode_acrg(res_A$subtype),
                   gc_TCGA          = as.character(res_T$subtype),  # NA = kein sicherer Call
                   gc_TCGA_forced   = res_T$forced,
                   row.names        = colnames(x))
}

# CGS-Ergebnis der Web-App einlesen und den Proben zuordnen
read_cgs <- function(file, samples) {
        cgs <- read.table(file, header = TRUE, sep = "\t")
        out <- cgs$Class[match(samples, cgs$Sample)]
        message(sprintf("  CGS %-28s fehlende Matches: %d", basename(file), sum(is.na(out))))
        out
}

# 120-Gen-Matrix für die CGS-Web-App schreiben (E5)
write_cgs_input <- function(eset, file) {
        genes120 <- read.table(din("consensus", "testMatrix.txt"), header = TRUE)$Symbol
        ex <- data.frame(Name = rownames(eset), exprs(eset), check.names = FALSE)
        write.table(ex[ex$Name %in% genes120, ], file, sep = "\t",
                    row.names = FALSE, quote = FALSE)
}

harmonised_cols <- c("Sex", "AJCC", "Age", "OS_months", "OS_Status", "Lauren",
                     "subtypeACRG", "subtypeTCGA", "subtypeCGS")

set_pdata <- function(eset, clin) {
        clin <- clin[colnames(eset), harmonised_cols]
        stopifnot(identical(rownames(clin), colnames(eset)))
        pData(eset) <- clin
        eset
}

# ==============================================================================
# 1. TCGA (STAD + EAC, N = 499)                                    [E1 -> RDS]
# ==============================================================================
message("1. TCGA")

# 1a) Expression (RSEM, cBioPortal). check.names: "TCGA-3M-AB46-01" -> "TCGA.3M.AB46.01"
df_genexp <- read.table(din("TCGA", "RSEM-STAD-EAC-16752x499.txt"),
                        sep = "\t", header = TRUE, stringsAsFactors = FALSE)
expr_T <- as.matrix(df_genexp[, -1])
rownames(expr_T) <- df_genexp$gene
storage.mode(expr_T) <- "numeric"

# 1b) Klinik: cBioPortal (Sample + Patient) für STAD und ESCA
rt <- function(f, ...) read.table(din("TCGA", f), sep = "\t", header = TRUE,
                                  stringsAsFactors = FALSE, ...)
clinSamp <- rbind(rt("STAD_N440_cBioPortal_data_clinical_sample.txt"),
                  rt("ESCA_N182_cBioPortal_data_clinical_sample.txt", quote = ""))
clinPat  <- rbind(rt("STAD_N440_cBioPortal_data_clinical_patient.txt"),
                  rt("ESCA_N182_cBioPortal_data_clinical_patient.txt"))

# 1c) Nature 2017 Supplement (u. a. Gastric_classification) + Feldauswahl
clinNature <- read_excel(din("TCGA", "Clinical_TCGA_ESCC_EAC_STAD.xlsx"))
clinFields <- read.table(din("TCGA", "mt_TCGA_RelMetafields.txt"), header = TRUE)

meta_T <- data.frame(SAMPLE_ID = chartr(".", "-", colnames(expr_T))) %>%
        left_join(clinSamp,   by = "SAMPLE_ID") %>%
        left_join(clinPat,    by = "PATIENT_ID") %>%
        left_join(clinNature, by = c("PATIENT_ID" = "barcode")) %>%
        select(all_of(clinFields$FIELD)) %>%
        as.data.frame() %>%
        type.convert(as.is = TRUE) %>%
        mutate(across(where(is.character), ~ na_if(.x, "")))   # leere Felder -> NA

# 1d) Cleaning: Lokalisation, OS, AJCC, Histologie, Lauren
mapLocation <- read.table(din("MapICD10Location.txt"), sep = "\t", header = TRUE)
meta_T <- meta_T %>%
        left_join(mapLocation, by = c("ICD_O_3_SITE" = "ICD_10")) %>%
        mutate(
                OS_MONTHS = as.numeric(gsub(",", ".", OS_MONTHS)),
                OS_STATUS = ifelse(OS_STATUS == "1:DECEASED", 1, 0),
                AJCC      = sub("([ABC])$", "", AJCC_PATHOLOGIC_TUMOR_STAGE),
                Histo     = factor(ICD_O_3_HISTOLOGY,
                                   levels = c("8140/3", "8144/3", "8145/3", "8211/3",
                                              "8255/3", "8260/3", "8480/3", "8490/3"),
                                   labels = c("nos", "intestinal", "diffuse", "tubular",
                                              "nos", "papillary", "mucinous", "signet ring")),
                LAUREN = case_when(
                        grepl("ESCA", SUBTYPE) ~ "EAC",
                        Histo %in% c("diffuse", "signet ring") |
                                grepl("diffuse", CANCER_TYPE_DETAILED, ignore.case = TRUE) ~ "GAC Diffuse",
                        Histo %in% c("intestinal", "tubular", "papillary") |
                                grepl("intestinal", CANCER_TYPE_DETAILED, ignore.case = TRUE) ~ "GAC Intestinal",
                        TRUE ~ "GAC NOS")
        )
rownames(meta_T) <- colnames(expr_T)
dsetT <- ExpressionSet(assayData = expr_T, phenoData = AnnotatedDataFrame(meta_T))
rm(df_genexp, expr_T, clinSamp, clinPat, clinNature, clinFields, mapLocation)

# ==============================================================================
# 2. ACRG (GSE62254, N = 300)                                    [E2 -> RDS]
# ==============================================================================
message("2. ACRG")
dsetA <- readRDS(din("ACRG", "ACRG_GSE62254_fRMA_Dset.rds"))  # fRMA, Gen-Symbole

meta_A <- read_excel(din("ACRG", "ACRG_Metadata_edited.xlsx")) %>%
        mutate(
                tumor_id   = paste0("T", tumor_id),
                OS_STATUS  = case_when(
                        follow_up_status %in% c("dead_dueto_relapse", "dead_no_disease", "dead_unknown") ~ 1,
                        follow_up_status %in% c("alive_no_disease", "alive_relapse") ~ 0,
                        TRUE ~ NA_real_),
                ajcc_stage = ifelse(ajcc_stage %in% c("I", "II", "III", "IV"), ajcc_stage, NA),
                lauren     = ifelse(lauren %in% c("intestinal", "diffuse", "mixed"), lauren, "NOS"),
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
# 3. Singapore (GSE15459, N = 192)                               [E3 -> RDS]
# ==============================================================================
message("3. Singapore")
dsetS <- readRDS(din("other_cohorts", "GSE15459_17042026_dset.rds"))

# ==============================================================================
# 4. Yonsei (GSE84437 SuperSeries, N = 433; Paper: Subserie GSE84433, N = 357)
# ==============================================================================
message("4. Yonsei")

# 4b) Optional: Rohdatensatz direkt aus GEO bauen (Series Matrices der Subserien
#     GSE84426 [N=76] + GSE84433 [N=357], Illumina HumanHT-12 V3, GPL6947).
#     Die SuperSeries GSE84437 enthält inzwischen 50 weitere, später ergänzte Proben
#     (GSM4419xxx) und wird daher nicht verwendet.
#     Verarbeitung: log2(x + 1); je Gen-Symbol die Probe mit höchstem Mittelwert.
#     Abgleich mit dem gespeicherten Datensatz (Stand 22.05.2026): Klinik identisch,
#     ~98 % der Gene exakt identisch (abweichende Probe-Auswahl bei ~500 Genen).
build_yonsei_from_geo <- function(destdir = din("other_cohorts", "GEO")) {
        if (!requireNamespace("GEOquery", quietly = TRUE))
                stop("Bitte zuerst BiocManager::install('GEOquery')")
        dir.create(destdir, recursive = TRUE, showWarnings = FALSE)
        series <- c("GSE84426", "GSE84433")
        gse <- lapply(series, function(id)
                GEOquery::getGEO(id, GSEMatrix = TRUE, destdir = destdir)[[1]])
        probes <- Reduce(intersect, lapply(gse, featureNames))
        expr   <- log2(do.call(cbind, lapply(gse, function(e) exprs(e)[probes, ])) + 1)
        ph     <- do.call(rbind, lapply(seq_along(gse), function(i) {
                p <- pData(gse[[i]])
                data.frame(
                        geo_id        = p$geo_accession,
                        array_id      = p$title,
                        age           = as.numeric(p[["age:ch1"]]),
                        os_censor     = as.numeric(p[["death:ch1"]]),
                        os_time_mo    = as.numeric(p[["duration overall survival:ch1"]]),
                        n_stage       = p[["pnstage:ch1"]],
                        t_stage       = p[["ptstage:ch1"]],
                        sex           = p[["Sex:ch1"]],
                        geo_accession = series[i],
                        row.names     = p$geo_accession)
        }))
        # Probes -> Gen-Symbole: Probe mit höchstem mittleren Signal
        sym  <- fData(gse[[1]])[probes, "Symbol"]
        avg  <- rowMeans(expr, na.rm = TRUE)
        ord  <- order(sym, -avg)
        keep <- ord[!duplicated(sym[ord]) & !is.na(sym[ord]) & sym[ord] != "" & !is.na(avg[ord])]
        expr <- expr[keep, ]
        rownames(expr) <- sym[keep]
        ExpressionSet(expr[, rownames(ph)], phenoData = AnnotatedDataFrame(ph))
}

if (REBUILD_YONSEI_GEO) {
        dsetY_all <- build_yonsei_from_geo()
} else {
        dsetY_all <- readRDS(din("other_cohorts", "GSE84437_22052026_dset.rds"))
}

# ==============================================================================
# 5. Molekulare Klassifikation: GCclassifier (TCGA- und ACRG-System)
# ==============================================================================
message("5. GCclassifier")
gcT <- classify_gc(dsetT,     clamp_negative = TRUE)
gcA <- classify_gc(dsetA,     clamp_negative = FALSE)
gcS <- classify_gc(dsetS,     clamp_negative = TRUE)
gcY <- classify_gc(dsetY_all, clamp_negative = FALSE)   # auf allen 433 klassifiziert

# Regeln je Kohorte:
#   TCGA:  subtypeTCGA = publizierte Klassifikation (Nature 2014/2017), sonst Classifier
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
# 6. Consensus-Klassifikation CGS1–6 (Jeong et al., Mol Cancer 2023)    [E5]
#    Die Web-App normalisiert kohortenweise -> Yonsei wurde mit allen 433 Proben
#    hochgeladen.
# ==============================================================================
message("6. CGS")
if (EXPORT_CGS_INPUT) {
        write_cgs_input(dsetT,     din("consensus", "TCGA.txt"))
        write_cgs_input(dsetA,     din("consensus", "ACRG.txt"))
        write_cgs_input(dsetS,     din("consensus", "Sing.txt"))
        write_cgs_input(dsetY_all, din("consensus", "Yonsei.txt"))
        stop("CGS-Inputs geschrieben. Jetzt Upload in die Web-App, Ergebnisse als ",
             "data/consensus/CGS_*.txt speichern, Schalter zurücksetzen und neu starten.")
}
dsetT$subtypeCGS     <- read_cgs(din("consensus", "CGS_TCGA.txt"), colnames(dsetT))
dsetA$subtypeCGS     <- read_cgs(din("consensus", "CGS_ACRG.txt"), colnames(dsetA))
dsetS$subtypeCGS     <- read_cgs(din("consensus", "CGS_Sing.txt"), colnames(dsetS))
dsetY_all$subtypeCGS <- read_cgs(din("consensus", "CGS_Yon.txt"),  colnames(dsetY_all))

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
# 8. Qualitätskontrolle
# ==============================================================================
message("8. QC")
dset_list <- list(TCGA = dsetT, ACRG = dsetA, Yonsei = dsetY, Singapore = dsetS)
expected_n <- c(TCGA = 499, ACRG = 300, Yonsei = 357, Singapore = 192)
stopifnot(sapply(dset_list, ncol) == expected_n[names(dset_list)])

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

# ==============================================================================
# 9. Export
# ==============================================================================
message("9. Export nach ", OUT_DIR)
saveRDS(dsetT, file.path(OUT_DIR, basename(FILES$TCGA)))
saveRDS(dsetA, file.path(OUT_DIR, basename(FILES$ACRG)))
saveRDS(dsetY, file.path(OUT_DIR, basename(FILES$Yonsei)))
saveRDS(dsetS, file.path(OUT_DIR, basename(FILES$Singapore)))

# Regulons (ARACNe, extern erzeugt -> E6): unverändert übernehmen, md5 prüfen
for (f in c("TCGA_N499_TF_network.rds", "ACRG_N300_TF_network.rds")) {
        src <- din("regulons", f)
        dst <- file.path(PATHS$aracne, f)
        if (!file.exists(dst) || tools::md5sum(src) != tools::md5sum(dst)) {
                file.copy(src, dst, overwrite = TRUE)
        }
        message(sprintf("  %-28s md5 %s", f, tools::md5sum(dst)))
}

writeLines(capture.output(sessionInfo()),
           file.path(PATHS$output, "01_sessionInfo.txt"))
message("Fertig.")
