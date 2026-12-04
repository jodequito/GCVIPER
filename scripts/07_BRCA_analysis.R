rm(list= ls())
# ---------------- Load Required Libraries -------------------------------------
library(Biobase)
library(writexl)
library(dplyr)
library(stringr)
library(gtsummary)
library(flextable)

# ------------------ MAIN PART 1: READ DATA AND ESET-GENERATOR------------------

# --- 1.1 Load Raw Datasets ---
BRCA <- read.delim("data/other_cohorts/BRCA/BRCA_Clinical_N1082.tsv", row.names = 1)
BRCA_tf <- readRDS("data/other_cohorts/BRCA/TF_network.rds") 
BRCA_expr <- read.delim("data/other_cohorts/BRCA/RSEM-BRCA-20518x1082.txt", row.names = 1)

# --- 1.2 Harmonize and Align Sample Identifiers ---
rownames(BRCA) <- gsub("\\.", "-", rownames(BRCA))
colnames(BRCA_expr) <- gsub("\\.", "-", colnames(BRCA_expr))
common_samples <- intersect(rownames(BRCA), colnames(BRCA_expr))

write_xlsx(BRCA, path = "data/other_cohorts/BRCA/BRCA_clinical.xlsx")

# Filter expression and clinical data to common samples
BRCA_expr <- as.matrix(BRCA_expr[, common_samples])
BRCA <- BRCA[common_samples, ]

# --- 1.3 Assemble and Save ExpressionSet ---
metadata <- data.frame(labelDescription = colnames(BRCA), row.names = colnames(BRCA))
pheno <- new("AnnotatedDataFrame", data = BRCA, varMetadata = metadata)

BRCA_eset <- ExpressionSet(assayData = BRCA_expr, phenoData = pheno)
saveRDS(BRCA_eset, "data/other_cohorts/BRCA/BRCA_eset.rds")

# ---------Clinical Analysis: Table 1------------------------------------------
BRCA_eset <- readRDS("data/other_cohorts/BRCA/BRCA_eset.rds")

brca_table <- pData(BRCA_eset) %>%
        select(Subtype, Cancer.Type.Detailed) %>%
        mutate(
                Subtype = factor(Subtype, levels = c("BRCA_Basal", "BRCA_LumA", "BRCA_LumB", "BRCA_Her2", "BRCA_Normal")),
                Cancer.Type.Detailed = as.factor(Cancer.Type.Detailed)
        ) %>%
        tbl_cross(
                row = Cancer.Type.Detailed,
                col = Subtype,
                percent = "row",             # Calculates percentages across each row
                margin = c("row", "column"), # Adds both row totals (100%) and column totals
                margin_text = "Total",
                missing = "ifany",        
                missing_text = "NA"
        ) %>%
        bold_labels()

brca_table %>% as_flex_table()

save_as_docx(brca_table%>%as_flex_table(), path = "data/other_cohorts/BRCA/brca_tabelle_word.docx")

#--------------Survival und Kaplan Meier Chart --------------------------------- 
##AJCC Stadium als confounder ermitteln:
library(stringr)
library(dplyr)
library(dplyr)
library(stringr)

pData(BRCA_eset) <- pData(BRCA_eset)%>%
        mutate(
                # --- HIER DIE UMSCHREIBUNG EINFÜGEN ---
                Cancer.Type.Detailed = if_else(
                        Cancer.Type.Detailed == "Invasive Breast Carcinoma", 
                        "Breast Invasive Carcinoma (NOS)", 
                        Cancer.Type.Detailed),
                
                # 1. Hauptstadium über die Reihenfolge ermitteln
                AJCC = case_when(
                        str_detect(Neoplasm.Disease.Stage.American.Joint.Committee.on.Cancer.Code, "IV")  ~ 4,
                        str_detect(Neoplasm.Disease.Stage.American.Joint.Committee.on.Cancer.Code, "III") ~ 3,
                        str_detect(Neoplasm.Disease.Stage.American.Joint.Committee.on.Cancer.Code, "II")  ~ 2,
                        str_detect(Neoplasm.Disease.Stage.American.Joint.Committee.on.Cancer.Code, "I")   ~ 1,
                        TRUE                                                                              ~ NA_real_
                ),
                
                # 2. In einen geordneten Faktor mit römischen Labeln umwandeln
                AJCC = factor(
                        AJCC, 
                        levels = c(1, 2, 3, 4),
                        labels = c("Stadium I", "Stadium II", "Stadium III", "Stadium IV"),
                        ordered = TRUE
                ),
                
                # 3. Alter berechnen
                Age = floor(abs(Birth.from.Initial.Pathologic.Diagnosis.Date) / 365.25),
                
                # 4. Fehlende Subtypen als "other" deklarieren
                Subtype = case_when(
                        is.na(Subtype) | Subtype == "" ~ "other",
                        TRUE                           ~ Subtype
                )
        ) %>%
        rename(
                OS_Months = Overall.Survival..Months.,
                OS_Status = Overall.Survival.Status
        )
pData(BRCA_eset)$OS_Status <- as.numeric(str_extract(pData(BRCA_eset)$OS_Status, "^\\d"))
saveRDS(BRCA_eset, "data/other_cohorts/BRCA/BRCA_eset_clean.rds")
#--------------Survival Analysis clinical data------------------------------
BRCA_eset <- BRCA_eset <- readRDS("data/other_cohorts/BRCA/BRCA_eset_clean.rds")
source("scripts/00_Generic_functions.R")
library(purrr)
library(survival)

BRCA <- pData(BRCA_eset)
plot_km(BRCA, "OS_Months", "OS_Status", "Subtype")


BRCA$Surv_obj <- Surv(BRCA$OS_Months, BRCA$OS_Status)

Subtype_comparison <- cox_adj(BRCA, 
                              vars = c("Subtype","Cancer.Type.Detailed"), 
                              adjvars = c("AJCC", "Age", "Sex"))
create_cox_summary_table(Subtype_comparison)
render_cox_table(Subtype_comparison)

plot_forest4(Subtype_comparison, sort_by = "hr")
library(open)
openxlsx::write.xlsx(as.data.frame(pData(BRCA_eset)), "data/other_cohorts/BRCA/BRCA_clin.xlsx")

#--------------PCA-------------------------------------------------------------
library(limma)
plot_cohort_mds(BRCA_eset, "Subtype")
plot_cohort_mds(BRCA_eset, "Cancer.Type.Detailed")

#-----------------msVIPER für Triple-N = Basal Subtype--------------------------
library(viper)
table(BRCA$Subtype)
sigBasal <- rowTtest(BRCA_eset, "Subtype", "BRCA_Basal", 
                     c("BRCA_Her2", "BRCA_LumA", "BRCA_LumB", "BRCA_Normal"))
sigBasal <- (qnorm(sigBasal$p.value/2, lower.tail = FALSE) * sign(sigBasal$statistic))[, 1]
# Nullmodell (Permutationen)
nmBasal  <- ttestNull(BRCA_eset, "Subtype", "BRCA_Basal", 
                      c("BRCA_Her2", "BRCA_LumA", "BRCA_LumB", "BRCA_Normal"), 
                      per = 100)
# msVIPER Analyse
msBasal  <- msviper(sigBasal, BRCA_tf, nmBasal)
msBasal$es$nes["ZEB1"]
summary(msBasal)
#masterReg_ACRG_diffuse <- get_top_regulators_extended(msACRG_diffuse, m_t2g, gene_atlas, n_top = 100)
# --------------msVIPER generic über all cancer types (ILC, IDC)-------------------------
library(viper)
subtypes <- levels(as.factor(BRCA_eset$Cancer.Type.Detailed))
subtypes <- c("Breast Invasive Carcinoma (NOS)", "Breast Invasive Ductal Carcinoma", 
              "Breast Invasive Lobular Carcinoma", "Breast Invasive Mixed Mucinous Carcinoma")
msVIPER_BRCA_Subtypes100 <- lapply(subtypes, function(st) {
        # Kontrollgruppe: Alle Subtypen außer dem aktuellen
        others <- setdiff(subtypes, st)
        print(st)
        # Signatur berechnen
        sig <- rowTtest(BRCA_eset, "Cancer.Type.Detailed", st, others)
        sig_vector <- (qnorm(sig$p.value/2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
        # Nullmodell berechnen (hier mit 1000 Iterationen für besseren FDR)
        nm <- ttestNull(BRCA_eset, "Cancer.Type.Detailed", st, others, per = 100)
        # msVIPER Lauf
        ms <- msviper(sig_vector, BRCA_tf, nm)
        return(ms)
})
names(msVIPER_BRCA_Subtypes) <- subtypes

summary(msVIPER_BRCA_Subtypes$`Breast Invasive Lobular Carcinoma`)
msLobular <- get_msviper_dataframe(msVIPER_BRCA_Subtypes$`Breast Invasive Lobular Carcinoma`)
msDuctal <- get_msviper_dataframe(msVIPER_BRCA_Subtypes$`Breast Invasive Ductal Carcinoma`)
msLobular%>%filter(Gene %in% myGenes)
msDuctal%>%filter(Gene %in% myGenes)
summary(msVIPER_BRCA_Subtypes$`Breast Invasive Ductal Carcinoma`)
#----------------------- Cox Modell berechnen und Viper auf Surv-Signatur-------
cox_results_BRCA <- t(apply(
        exprs(BRCA_eset), 
        1, 
        run_gene_cox, 
        surv_data = pData(BRCA_eset),
        time_col = "OS_Months",
        event_col = "OS_Status",
        confounders = c("Age", "Sex", "AJCC", "Subtype")
))

cox_BRCA <- as.data.frame(cox_results_BRCA)%>%
        mutate (adj.P.Val = p.adjust(P, method = "BH"))%>%
        arrange(adj.P.Val)
# extrahiere Z-Scores
cox_Z_BRCA <- cox_BRCA$Z
names(cox_Z_BRCA) <- rownames(cox_BRCA)
#Viper anwenden
library(viper)
cox_viper_BRCA <- msviper(ges = cox_Z_BRCA, 
                          regulon = BRCA_tf, 
                          ges.filter = FALSE)
summary(cox_viper_BRCA)
saveRDS(cox_viper_BRCA, file = "results/msViperResults/cox_viper_BRCA.rds")
#---------- ms_Viper aufbereitet------------------------------------------------
BRCA_Basal_MRs1 <- get_msviper_dataframe(msBasal) 
BRCA_Surv_MRs <- get_msviper_dataframe(cox_viper_BRCA)
head(BRCA_Surv_MRs)
#--------------mit GC Daten matchen--------------------------------------------
head(BRCA_Basal_MRs)
GC_msVipercomplist <- readRDS("results/msViperResults/msViper_Analysis_Subtypes_TCGAst.rds")
head(msSummary_GS)
BRCA_GS_comp <- GC_msVipercomplist$top_GS_Surv %>%
        # 1. Rang für die Ausgangstabelle berechnen (falls dort noch keiner drin ist)
        mutate(GS_Rank = row_number()) %>%
        
        # 2. TNBC-Daten anfügen (und Spalten direkt beim Join umbenennen)
        left_join(
                BRCA_Basal_MRs %>% rename(TNBC_Rank = Rang, NES_TNBC = NES), 
                by = c("MR" = "Gene")
        ) %>%
        # 3. Survival-Daten anfügen (und Spalten direkt beim Join umbenennen)
        left_join(
                BRCA_Surv_MRs %>% rename(BRCA_Surv_Rank = Rang, NES_BRCA_Surv = NES), 
                by = c("MR" = "Gene")
        ) %>%
        
        # 4. Gewünschte Spalten auswählen und finale Struktur festlegen
        # Hinweis: Prüfe, ob "NES_GS" und "NES_Survival" so in deiner Ausgangstabelle heißen!
        select(MR, NES_GS, NES_GS_Surv = NES_Survival, GS_Rank, NES_TNBC, NES_BRCA_Surv, TNBC_Rank, BRCA_Surv_Rank)

library(tidyverse)

BRCA_GS_comp %>%
        head(10) %>%
        select(MR, GS = NES_GS, TNBC = NES_TNBC) %>%
        pivot_longer(-MR) %>%
        mutate(MR = fct_inorder(MR) %>% fct_rev()) %>%
        ggplot(aes(value, MR, fill = name)) +
        geom_col(position = "dodge") +
        geom_vline(xintercept = 0, color = "gray50") +
        theme_minimal(base_size = 12) +
        scale_fill_manual(values = c("GS" = "#377eb8", "TNBC" = "#e41a1c")) + # Blau und Rot
        labs(x = "NES Score", y = NULL, fill = NULL) +
        theme(legend.position = "top", panel.grid.minor = element_blank())

library(tidyverse)

BRCA_GS_comp %>%
        head(10) %>%
        select(MR, `GS Surv` = NES_GS_Surv, `BRCA Surv` = NES_BRCA_Surv) %>%
        pivot_longer(-MR) %>%
        mutate(MR = fct_inorder(MR) %>% fct_rev()) %>%
        ggplot(aes(value, MR, fill = name)) +
        geom_col(position = "dodge") +
        geom_vline(xintercept = 0, color = "gray50") +
        theme_minimal(base_size = 12) +
        scale_fill_manual(values = c("GS Surv" = "#377eb8", "BRCA Surv" = "#ff7f00")) + # Identisches Blau und Orange
        labs(x = "NES Score", y = NULL, fill = NULL) +
        theme(legend.position = "top", panel.grid.minor = element_blank())

#-----BoxPlots Gene check------------------
# 1. Metadaten kopieren
plot_data <- pData(BRCA_eset)

# 2. ZEB1-Expression als neue Spalte hinzufügen
plot_data$ZCCHC24 <- as.numeric(exprs(BRCA_eset)["ZCCHC24", ])
# 3. Boxplot zeichnen
boxplot(ZCCHC24 ~ Subtype, data = plot_data,
        main = "ZCCHC24 Expression nach Subtyp",
        xlab = "Subtyp", 
        ylab = "Expression")

# 2. ZEB1-Expression als neue Spalte hinzufügen
plot_data$ZEB1 <- as.numeric(exprs(BRCA_eset)["ZEB1", ])
# 3. Boxplot zeichnen
boxplot(ZEB1 ~ Subtype, data = plot_data,
        main = "ZCCHC24 Expression nach Subtyp",
        xlab = "Subtyp", 
        ylab = "Expression")
BRCA_viper <- viper(BRCA_eset, regulon = BRCA_tf)
BRCA_viper$
        plot_data$MR_ZCCHC24 <- BRCA_viper["ZCCHC24",]
plot_data$MR_ZCCHC24 <- as.numeric(exprs(BRCA_viper)["ZCCHC24", ])
boxplot(MR_ZCCHC24 ~ Subtype, data = plot_data,
        main = "ZCCHC24 activity by subtype",
        xlab = "Subtyp", 
        ylab = "Expression")

plot_gene_by_subtype(BRCA_eset, gene_name = "ZCCHC24", 
                     y_label = "expression")
plot_gene_by_subtype(BRCA_viper, gene_name="ZCCHC24",
                     y_label = "activity")

plot_gene_by_subtype <- function(eset, gene_name, y_label = "Expression") {
        # 1. Prüfen, ob das gewünschte Gen überhaupt im ExpressionSet vorhanden ist
        if (!(gene_name %in% rownames(exprs(eset)))) {
                stop(paste("Fehler: Das Gen/Regulon", gene_name, "wurde im ExpressionSet nicht gefunden!"))
        }
        
        # 2. Prüfen, ob die Spalte 'Subtype' in den Metadaten existiert
        if (!("Subtype" %in% colnames(pData(eset)))) {
                stop("Fehler: Die Spalte 'Subtype' fehlt in den Metadaten (pData) des ExpressionSets!")
        }
        
        # 3. Temporären Daten-Frame aus den Metadaten erstellen
        plot_data <- pData(eset)
        
        # 4. Gen-Werte sicher über exprs() extrahieren und als Numerik anfügen
        plot_data$TargetGene <- as.numeric(exprs(eset)[gene_name, ])
        
        # 5. Boxplot generieren
        boxplot(TargetGene ~ Subtype, data = plot_data,
                main = paste(gene_name, "by subtype"),
                xlab = "subtype", 
                ylab = y_label,
                las = 2,            # Dreht die Subtyp-Beschriftungen, falls sie lang sind
                cex.axis = 0.8)     # Verkleinert die Achsenbeschriftung leicht für bessere Lesbarkeit
        
        # 6. Optional: Punkte der einzelnen Proben als 'Beeswarm/Jitter' darüberlegen
        #stripchart(TargetGene ~ Subtype, data = plot_data,
        #          vertical = TRUE, method = "jitter", jitter = 0.2,
        #           pch = 16, col = rgb(0, 0, 0, 0.15), add = TRUE)
}

#-----------------------Korrelationsanalyse TNBC vs. GS---------------------
myGenes <- BRCA_GS_comp %>% head(10) %>% pull(MR)
myGenes <- c("ZCCHC24", "ZEB1", "BNC2", "RUNX1T1", "ZFPM2", "TSHZ3", "PGR", "AR")
dsetT <- readRDS("data/TCGA/TCGA_DSET_CLEAN.rds")
regT <- readRDS("data/regulons/TCGA_N499_TF_network.rds")
STAD_viper <- viper(dsetT, regulon = regT)
# 2.1 Index der Basal-Proben ermitteln (Passe den Spaltennamen 'Subtype' ggf. an!)
brca_basal_idx <- which(pData(BRCA_viper)$Subtype == "BRCA_Basal")
# 2.2 VIPER-Matrix für die Top-10 Gene der Basal-Proben extrahieren
# exprs() holt die Matrix, [myGenes, brca_basal_idx] filtert Zeilen und Spalten
brca_matrix_subset <- exprs(BRCA_viper)[myGenes, brca_basal_idx]

# 2.3 Paarweise Pearson-Korrelationsmatrix berechnen
# t() transponiert die Matrix, da cor() Korrelationen zwischen SPALTEN berechnet
brca_cor_matrix <- cor(t(brca_matrix_subset), method = "pearson")

# 3.1 Index der GS-Proben im Magenkrebs-Objekt ermitteln
stad_gs_idx <- which(pData(STAD_viper)$subtypeTCGA == "GS")

# 3.2 VIPER-Matrix für die Top-10 Gene der GS-Proben extrahieren
stad_matrix_subset <- exprs(STAD_viper)[myGenes, stad_gs_idx]

# 3.3 Paarweise Pearson-Korrelationsmatrix berechnen
stad_cor_matrix <- cor(t(stad_matrix_subset), method = "pearson")
print("--- Korrelationsmatrix: BRCA (Basal Subtyp) ---")
print(round(brca_cor_matrix, 2))
print("--- Korrelationsmatrix: STAD (GS Subtyp) ---")
print(round(stad_cor_matrix, 2))

library(corrplot)
# 2. Heatmap für Brustkrebs (BRCA - Basal) erzeugen
corrplot(brca_cor_matrix, 
         method = "circle",           # Kreise als Visualisierung
         type = "upper",              # Nur die obere Dreiecksmatrix anzeigen
         order = "original",          # Reihenfolge deiner Genliste beibehalten
         tl.col = "black",            # Textfarbe der Gen-Labels
         tl.srt = 45,                 # Drehung der oberen Beschriftung um 45 Grad
         col = COL2("RdBu", 8),
         addCoef.col = "white",# Klassische Rot-Blau-Farbskala (-1 bis +1)
         title = "BRCA (Basal Subtyp)", 
         mar = c(0, 0, 2, 0))         # Ränder anpassen, damit Titel Platz hat

# 3. Heatmap für Magenkrebs (STAD - GS) erzeugen
corrplot(stad_cor_matrix, 
         method = "circle", 
         type = "upper", 
         order = "original", 
         tl.col = "black", 
         tl.srt = 45, 
         col = COL2("RdBu", 8),
         addCoef.col = "white",
         title = "STAD (GS Subtyp)", 
         mar = c(0, 0, 2, 0))

#-----------------Estimate Score berechnen und korrigieren----------------------
# PAKETE INITIALISIEREN
library(tidyestimate)
library(magrittr)
library(limma)
library(Biobase)

# 1. ESTIMATE-Scores berechnen & Proben-IDs vereinheitlichen
brca_common <- filter_common_genes(exprs(BRCA_eset), id = "hgnc_symbol", tell_missing = FALSE, find_alias = TRUE)
brca_scores <- estimate_score(brca_common, is_affymetrix = FALSE)

rownames(brca_scores)      <- gsub("\\.", "-", brca_scores$sample)
colnames(BRCA_eset)        <- gsub("\\.", "-", colnames(BRCA_eset))
rownames(pData(BRCA_eset)) <- gsub("\\.", "-", rownames(pData(BRCA_eset)))

# Scores direkt in das ExpressionSet injizieren (Mit deinen exakten Spaltennamen)
BRCA_eset$Stromal_Score <- as.numeric(brca_scores[rownames(pData(BRCA_eset)), "stromal"])
BRCA_eset$Immune_Score  <- as.numeric(brca_scores[rownames(pData(BRCA_eset)), "immune"])

# 2. Batch-Effekt (TME-Einfluss) auspartialisieren
brca_kovariaten <- cbind(BRCA_eset$Stromal_Score, BRCA_eset$Immune_Score)
brca_design     <- model.matrix(~ Subtype, data = pData(BRCA_eset))
brca_expr_clean <- removeBatchEffect(exprs(BRCA_eset), covariates = brca_kovariaten, design = brca_design)

# NUR Stromal Score als Kovariante nutzen
brca_kovariaten <- as.matrix(BRCA_eset$Stromal_Score)
brca_design     <- model.matrix(~ Subtype, data = pData(BRCA_eset))
brca_expr_estimate <- removeBatchEffect(exprs(BRCA_eset), covariates = brca_kovariaten, design = brca_design)


BRCA_eset_estimate        <- BRCA_eset
exprs(BRCA_eset_estimate) <- brca_expr_estimate

# 3. VIPER-Signatur & Nullmodell auf bereinigten Daten

sigBasal_est <- rowTtest(BRCA_eset_estimate, "Subtype", "BRCA_Basal", subtypes_ref)
sig_vector   <- (qnorm(sigBasal_est$p.value / 2, lower.tail = FALSE) * sign(sigBasal_est$statistic))[, 1]
nmBasal_est  <- ttestNull(BRCA_eset_clean, "Subtype", "BRCA_Basal", subtypes_ref, per = 100)
msBasal_est        <- msviper(sig_vector, BRCA_tf, nmBasal_est)

BRCA_Basal_MRs_est <- get_msviper_dataframe(msBasal_est)

genes_check <- c("ZEB1", "ZCCHC24")
BRCA_Basal_MRs_est[BRCA_Basal_MRs_est$Gene %in% genes_check, ]
BRCA_Basal_MRs[BRCA_Basal_MRs$Gene %in% genes_check, ]


#------------ Analysis of Subtypes and Cancer Types ----------------------
# Create combined phenotype column
pData(BRCA_eset)$Combined_Type_Subtype <- paste(
        pData(BRCA_eset)$Cancer.Type.Detailed,
        pData(BRCA_eset)$Subtype,
        sep = "_"
)

# Define strata and target combinations
main_types <- c("Breast Invasive Ductal Carcinoma", "Breast Invasive Lobular Carcinoma")
mol_subtypes <- c("BRCA_Basal", "BRCA_LumA", "BRCA_LumB", "BRCA_Her2", "BRCA_Normal")
target_combos <- as.vector(outer(main_types, mol_subtypes, paste, sep = "_"))
target_combos

# Run pipeline for selected combinations
msVIPER_Combined <- run_msviper_subtypes_parallel(
        eset = BRCA_eset, 
        subtype_col = "Combined_Type_Subtype",   
        tf_network = BRCA_tf,
        per = 1000,                                
        selected_subtypes = target_combos,    
        min_samples = 20                           
)

msVIPER_Combined <- append(msVIPER_Combined, list(surv = cox_viper_BRCA))
saveRDS(msVIPER_Combined, file = "results/msViperResults/msVIPER_BRCA.rds")
#----------------------Check and comparison to key Genes gastric cancer---------
library(dplyr)
library(purrr)
library(stringr)
library(writexl)

# --- 1. Load Data & Flatten msVIPER List ---
msVIPER_Combined <- readRDS("results/msViperResults/msVIPER_BRCA.rds")
GC_msVipercomplist <- readRDS("results/msViperResults/msViper_Analysis_Subtypes_TCGAst.rds")

msVIPER_All_Combined_DF <- imap_dfr(msVIPER_Combined, function(ms_obj, name) {
        get_msviper_dataframe(ms_obj) %>% mutate(Subtype_Combo = name)
})

# --- 2. Clean Subtype Names & Reshape to Wide Format (Single Step) ---
brca_wide <- msVIPER_All_Combined_DF %>%
        mutate(Subtype_Combo = str_replace_all(Subtype_Combo, c("Breast Invasive Ductal Carcinoma_(BRCA_)?" = "Ductal_",
                                                                "Breast Invasive Lobular Carcinoma_(BRCA_)?" = "Lobular_"))) %>%
        reshape(idvar = "Gene", timevar = "Subtype_Combo", direction = "wide")

# --- 3. Process Gastric Cancer (GS) Reference Formats ---
NES_GS_long <- GC_msVipercomplist$msSummary_GS %>%
        select(MR = MR, NES.GS = Stouffer_NES, FDR.GS = FDR_at_cutoff) %>%
        arrange(desc(NES.GS)) %>% mutate(Rang_GS = row_number())

NES_GS_top <- GC_msVipercomplist$top_GS_Surv %>%
        select(MR, 
               NES.GS   = NES_GS,                                   # Standardized to NES.GS
               FDR.GS   = FDR_Cutoff_GS, 
               NES.Surv = NES_Survival,                             # Standardized to NES.Surv
               FDR_Surv = FDR_Cutoff_Survival) %>%
        arrange(desc(NES.GS)) %>% mutate(Rang_GS = row_number())

# --- 4. Merge Datasets for Downstream Analysis ---
BRCA_GS_top  <- NES_GS_top %>% left_join(brca_wide, by = c("MR" = "Gene"))
BRCA_GS_long <- NES_GS_long %>% left_join(brca_wide, by = c("MR" = "Gene"))
head(BRCA_GS_top)
# --- 5. Export to Excel File ---
export_list <- list(
        BRCA_GS_top  = BRCA_GS_top,
        BRCA_GS_long = BRCA_GS_long
)

write_xlsx(export_list, path = "results/msViperResults/BRCA_GS_comparison.xlsx")
#----------------------Heatmap for Top 30 GS-MRs with impact on Survival-----
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
# --- 1. Heatmap Plotting Function (Ultra-lean using standardized NES. columns) ---
plot_heatmap <- function(subset_data, title) {
        
        # Reshape data on-the-fly
        plot_data <- subset_data %>%
                select(MR, starts_with("NES.")) %>%
                pivot_longer(cols = -MR, names_to = "Type", values_to = "NES") %>%
                mutate(
                        Type = str_replace(Type, "^NES\\.", ""),
                        NES  = round(NES, 2),
                        MR   = factor(MR, levels = rev(subset_data$MR)),
                        # Enforce final X-axis order: GS first, Surv second, then BRCA subtypes
                        Type = factor(Type, levels = c("GS", "Surv", setdiff(unique(Type), c("GS", "Surv"))))
                )
        
        # Standard ggplot heatmap pipeline
        ggplot(plot_data, aes(x = Type, y = MR, fill = NES)) +
                geom_tile(color = "white", size = 0.3) + 
                geom_text(aes(label = sprintf("%.2f", NES)), color = "black", size = 2.5) +
                scale_fill_gradientn(
                        colors = c("blue", "white", "tomato", "red"),
                        values = scales::rescale(c(min(plot_data$NES, na.rm=TRUE), 0, 2, max(plot_data$NES, na.rm=TRUE))),
                        name = "NES"
                ) +
                theme_minimal() + 
                labs(title = title, x = "Analysis / Subtype Combo", y = "Gene (MR)") +
                theme(
                        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
                        axis.text.y = element_text(size = 8, face = "bold"), 
                        panel.grid = element_blank(),
                        plot.title = element_text(hjust = 0.5, face = "bold")
                )
}

# --- 2. Generate Your Plots on-the-fly ---

# Custom Gene List (in exact defined order)
myGenes <- c("ZCCHC24", "ZEB1", "BNC2", "RUNX1T1", "ZFPM2", "TSHZ3", "PGR", "AR")

plot_heatmap(
        BRCA_GS_top %>% filter(MR %in% myGenes) %>% arrange(match(MR, myGenes)),
        title = "STAD-GS EMT network MRs in BRCA"
)

# Top 30 Risk and Protective Genes
plot_heatmap(BRCA_GS_top %>% head(30), title = "Top 30 Up-Regulated STAD-GS Risk Genes")
plot_heatmap(BRCA_GS_top %>% tail(30), title = "Top 30 Down-Regulated STAD-GS Protective Genes")

#--------------------correlation analysis-------------------------------------
# --- 1. Global Correlation Matrix & Plot ---
# Filter significant Gastric Cancer genes directly from the long table
sig_genes_df <- BRCA_GS_long %>%
        filter(FDR.GS < 0.2 & abs(NES.GS) > 1)
# alternative
sig_genes_df <- BRCA_GS_top

# Extract only the NES columns for the global correlation matrix
corr_mat <- sig_genes_df %>%
        select(starts_with("NES.")) %>%
        as.matrix() %>%
        cor(method = "pearson", use = "complete.obs")

# Clean column and row names for elegant visualization
colnames(corr_mat) <- rownames(corr_mat) <- gsub("^NES\\.", "", colnames(corr_mat))

corrplot(
        corr_mat, method = "circle", type = "upper", order = "original",
        tl.col = "black", tl.srt = 45, col = COL2("RdBu", 8), addCoef.col = "white", number.cex = 0.7,
        title = paste("Filtered Correlation (n =", nrow(sig_genes_df), ")"), mar = c(0, 0, 2, 0)
)
# --- Generic Scatterplot Function (Fixed & Safe) ---
plot_correlation_scatter <- function(df, subtype) {
        col <- paste0("NES.", subtype)
        
        # Check if column exists
        if (!col %in% colnames(df)) stop(paste("Column", col, "not found!"))
        
        # Identify correct FDR column (FDR or FDR.GS)
        fdr_col <- if ("FDR.GS" %in% colnames(df)) "FDR.GS" else "FDR"
        
        # Filter data safely
        d <- df[df[[fdr_col]] < 1 & abs(df$NES.GS) > 0 & !is.na(df[[col]]), ]
        
        # Abort if table is empty
        if (nrow(d) == 0) stop(paste("No significant genes found for subtype:", subtype))
        
        # Compute R and plot
        r <- round(cor(d$NES.GS, d[[col]], method = "pearson"), 2)
        plot(d$NES.GS, d[[col]], pch = 16, col = "steelblue", 
             xlab = "GS NES", ylab = paste(subtype, "NES"),
             main = paste0("GS vs ", subtype, " (R = ", r, ", n = ", nrow(d), ")"))
        abline(h = 0, v = 0, col = "gray")
        abline(lm(d[[col]] ~ d$NES.GS), col = "red", lwd = 2)
}


plot_correlation_scatter(BRCA_GS_long, "Ductal_LumA")
plot_correlation_scatter(BRCA_GS_top, "Ductal_LumA")


#---------------------Viper Cox Analyse ----------------------------------------
BRCA_eset <- readRDS("data/other_cohorts/BRCA/BRCA_eset_clean.rds")
BRCA_tf <- readRDS("data/other_cohorts/BRCA/TF_network.rds")
myGenes<- c("ZCCHC24", "ZEB1", "BNC2", "GRHL2", "IRF6", "HNF1A")
viperBRCA <- viper(BRCA_eset, BRCA_tf)
pData(BRCA_eset) <- pData(BRCA_eset) %>%
        rename(OS_months = OS_Months)%>%
        mutate(Cohort = "BRCA")

plot_cohort_mds(viperBRCA, "Subtype")
pData(viperBRCA)$Progression.Free.Status <- as.numeric(sub(":.*", "", pData(viperBRCA)$Progression.Free.Status))

BRCA_Gene_HRs <- scan_genes_by_group(list(BRCA = viperBRCA), myGenes, 
                                     #covariates = c("Age", "Sex", "AJCC"),
                                     time_col = "Progress.Free.Survival..Months.", 
                                     status_col = "Progression.Free.Status",
                                     split_col= "Subtype", method = "median",
)
BRCA_Gene_HRs$Gene <- factor(BRCA_Gene_HRs$Gene, levels = rev(myGenes))
View(pData(viperBRCA))
View(BRCA_Gene_HRs)
plot_cox_dotplot(BRCA_Gene_HRs, use_fdr = FALSE, 
                 title = "EMT Checkpoint MRs over BRCA (Pooled, stratified Cox Hazard Ratios)")


View(BRCA_Gene_HRs)

table(BRCA_pheno$Cancer.Type.Detailed)
source("scripts/00_Generic_functions.R")
library(purrr)
library(survival)
BRCA_pheno <- pData(BRCA_eset)
colnames(BRCA_pheno)
#plot_km(BRCA, "OS_Months", "OS_Status", "Subtype")
myGenes <- 
        
        BRCA$Surv_obj <- Surv(BRCA$OS_Months, BRCA$OS_Status)

colnames(pData(viper_pooled))




# 2. Harmonize columns to match your standard schema
brca_clin_clean <- brca_meta_raw %>%
        transmute(
                Patient_Key  = substr(gsub("-", ".", Patient.ID), 1, 12),
                Age          = as.numeric(Age),
                Sex          = as.character(Sex),
                # Convert "Stadium II" -> "II" (and empty strings to NA)
                AJCC         = gsub("^Stadium\\s+", "", as.character(AJCC)),
                AJCC         = ifelse(AJCC == "", NA_character_, AJCC),
                Histology    = as.character(Oncotree.Code),
                # Strip "BRCA_" prefix and convert "other" / empty to NA
                subtypePAM50 = gsub("^BRCA_", "", as.character(Subtype)),
                subtypePAM50 = ifelse(subtypePAM50 %in% c("", "other"), NA_character_, subtypePAM50),
                OS_months    = as.numeric(OS_Months),
                OS_Status    = as.numeric(OS_Status)
        ) %>%
        distinct(Patient_Key, .keep_all = TRUE)

# 3. Match with sample barcodes in BRCA_eset
eset_samples <- colnames(exprs(BRCA_eset))
eset_keys    <- substr(gsub("-", ".", eset_samples), 1, 12)

idx <- match(eset_keys, brca_clin_clean$Patient_Key)

matched_pdata <- brca_clin_clean[idx, ] %>%
        select(-Patient_Key) %>%
        as.data.frame()

rownames(matched_pdata) <- eset_samples
pData(BRCA_eset) <- matched_pdata

cat("Matched BRCA samples:", sum(!is.na(BRCA_eset$subtypePAM50)), "of", ncol(BRCA_eset), "\n")
table(BRCA_eset$subtypePAM50, useNA = "always")
table(matched_pdata$Histology)

saveRDS(BRCA_eset, "data/other_cohorts/BRCA/BRCA_eset_clean2.rds")



