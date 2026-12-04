# this script matches 4 datasets with super 6 classficiation acc. Jeong, Y.S., Eun, YG., 
#Lee, S.H. et al. Clinically conserved genomic subtypes of gastric adenocarcinoma. 
#Mol Cancer 22, 147 (2023). https://doi.org/10.1186/s12943-023-01796-w

# load expression sets TCGA, ACRG, YONSEI, Singapore
library(Biobase)
library(dplyr)

# 1. Alle Datasets und die 120-Gen-Referenz laden
dsetT <- readRDS("data/TCGA/TCGA_DSET_CLEAN.rds")
dsetA <- readRDS("data/ACRG/ACRG_EXPR_META.rds")
dsetSing <- readRDS("data/other_cohorts/dsetSing2_GC_GSE15459.rds")
dsetYon <- readRDS("data/other_cohorts/dsetYonsei2_GC_GSE84437.rds")

example120 <- read.table("data/consensus/testMatrix.txt", header = TRUE)
genes120 <- example120$Symbol

# ==========================================
# TCGA Kohorte verarbeiten & exportieren
# ==========================================
exT <- cbind(Name = rownames(exprs(dsetT)), as.data.frame(exprs(dsetT)))
exT <- exT %>% filter(Name %in% genes120)
write.table(exT, file = "data/consensus/TCGA.txt",
            sep = "\t", 
            row.names = FALSE, 
            quote = FALSE)

# ==========================================
# ACRG Kohorte verarbeiten & exportieren
# ==========================================
exA <- cbind(Name = rownames(exprs(dsetA)), as.data.frame(exprs(dsetA)))
exA <- exA %>% filter(Name %in% genes120)
write.table(exA, file = "data/consensus/ACRG.txt",
            sep = "\t", 
            row.names = FALSE, 
            quote = FALSE)

# ==========================================
# Singapore Kohorte (Sing) verarbeiten & exportieren
# ==========================================
exSing <- cbind(Name = rownames(exprs(dsetSing)), as.data.frame(exprs(dsetSing)))
exSing <- exSing %>% filter(Name %in% genes120)
write.table(exSing, file = "data/consensus/Sing.txt",
            sep = "\t", 
            row.names = FALSE, 
            quote = FALSE)
View(exSing)
# ==========================================
# Yonsei Kohorte (Yon) verarbeiten & exportieren
# ==========================================
exYon <- cbind(Name = rownames(exprs(dsetYon)), as.data.frame(exprs(dsetYon)))
exYon <- exYon %>% filter(Name %in% genes120)
write.table(exYon, file = "data/consensus/Yonsei.txt",
            sep = "\t", 
            row.names = FALSE, 
            quote = FALSE)

# ==========================================
# Ergebnistabellen nach dem Web-Upload einlesen (Beispiel TCGA)
# ==========================================
# 1. Einlesen der heruntergeladenen CGS-Ergebnisse
# (Achte darauf, ob die Dateien aus der App mit Tabulator oder Komma getrennt sind; ggf. sep="," ergänzen)
CGS_TCGA <- read.table("data/consensus/CGS_TCGA.txt", header = TRUE)
CGS_ACRG <- read.table("data/consensus/CGS_ACRG.txt", header = TRUE)
CGS_Sing <- read.table("data/consensus/CGS_Sing.txt", header = TRUE)
CGS_Yon  <- read.table("data/consensus/CGS_Yon.txt", header = TRUE)
CGS_CCLE <- read.table("data/consensus/CGS_CCLE_52lines_STAD_EAC.txt", header = TRUE)
# ==============================================================================
# match CGS results
# ==============================================================================

# ---- TCGA ----
# Findet für jede Probe im dsetT die exakte Zeilenposition in der CGS-Tabelle
idx_T <- match(rownames(pData(dsetT)), CGS_TCGA$Sample)
dsetT$subtypeCGS <- CGS_TCGA$Class[idx_T]

# ---- ACRG ----
rownames(pData(dsetA)) <- colnames(exprs(dsetA))
idx_A <- match(rownames(pData(dsetA)), CGS_ACRG$Sample)
dsetA$subtypeCGS <- CGS_ACRG$Class[idx_A]


# ---- Singapore (Sing) ----
idx_Sing <- match(rownames(pData(dsetSing)), CGS_Sing$Sample)
dsetSing$subtypeCGS <- CGS_Sing$Class[idx_Sing]

# ---- Yonsei (Yon) ----
idx_Yon <- match(rownames(pData(dsetYon)), CGS_Yon$Sample)
dsetYon$subtypeCGS <- CGS_Yon$Class[idx_Yon]





# Quality check==============================================================================
cat("Fehlende Matches bei TCGA:", sum(is.na(dsetT$subtypeCGS)), "\n")
cat("Fehlende Matches bei ACRG:", sum(is.na(dsetA$subtypeCGS)), "\n")
cat("Fehlende Matches bei Sing:", sum(is.na(dsetSing$subtypeCGS)), "\n")
cat("Fehlende Matches bei Yon :", sum(is.na(dsetYon$subtypeCGS)), "\n")





# Verteilung der neuen Subtypen pro Kohorte anzeigen
table(dsetT$subtypeCGS, dsetT$subtypeTCGA, useNA = "always")
table(dsetA$subtypeCGS, useNA = "always")

# Eine kompakte Schleife spart Codezeilen und listet alle Vergleiche direkt auf
datasets <- list(TCGA = dsetT, ACRG = dsetA, Sing = dsetSing, Yon = dsetYon)

for (name in names(datasets)) {
        cat("\n=================== KOLLEKTIV:", name, "===================\n")
        
        # CGS vs TCGA
        if ("subtypeTCGA" %in% colnames(pData(datasets[[name]]))) {
                cat("\n[+] vs. TCGA:\n")
                print(table(datasets[[name]]$subtypeCGS, datasets[[name]]$subtypeTCGA, useNA = "always"))
        }
        
        # CGS vs ACRG
        if ("subtypeACRG" %in% colnames(pData(datasets[[name]]))) {
                cat("\n[+] vs. ACRG:\n")
                print(table(datasets[[name]]$subtypeCGS, datasets[[name]]$subtypeACRG, useNA = "always"))
        }
}
library(Biobase)
library(dplyr)

# Liste der Kohorten für eine kompaktere Verarbeitung
cohort_list <- list(dsetT = dsetT, dsetA = dsetA, dsetSing = dsetSing, dsetYon = dsetYon)

for (name in names(cohort_list)) {
        if ("subtypeACRG" %in% colnames(pData(cohort_list[[name]]))) {
                
                # Gezieltes Umbenennen aller drei Subtypen via dplyr::recode
                pData(cohort_list[[name]])$subtypeACRG <- recode(
                        pData(cohort_list[[name]])$subtypeACRG,
                        "MSS/EMT"   = "EMT",
                        "MSS/TP53+" = "MSS/TP53pos",
                        "MSS/TP53-" = "MSS/TP53neg"
                )
                
        }
}

dsetT    <- cohort_list$dsetT
dsetA    <- cohort_list$dsetA
dsetSing <- cohort_list$dsetSing
dsetYon  <- cohort_list$dsetYon

# Kurzer Kontroll-Check im Terminal (Beispiel ACRG Kohorte)
table(dsetYon$subtypeTCGA, useNA = "always")

# Setup cohort list
library(ggplot2)
library(ggalluvial)
library(dplyr)

# Setup cohort list
cohorts <- list(TCGA = dsetT, ACRG = dsetA, Sing = dsetSing, Yon = dsetYon)
table(dsetYon$subtypeTCGA, useNA = "ifany")

# Open a single multi-page PDF document
pdf("data/consensus/All_Cohorts_Sankey_Plots.pdf", width = 5, height = 5)

# Helper function to generate standardized plots with CGS on the right (axis2)
plot_sankey_to_pdf <- function(data, hist_var, cgs_var, cohort_name) {
        df <- data.frame(
                Hist = as.factor(pData(data)[[hist_var]]),
                CGS  = as.factor(pData(data)[[cgs_var]])
        ) %>% na.omit() %>% count(Hist, CGS)
        
        p <- ggplot(df, aes(y = n, axis1 = Hist, axis2 = CGS)) +
                # Color streams by historical subtype for a natural left-to-right flow gradient
                geom_alluvium(aes(fill = Hist), width = 1/6, alpha = 0.6, knot.pos = 0.4) +
                geom_stratum(width = 1/6, fill = "gray95", color = "gray50") +
                geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.0, fontface = "bold") +
                scale_x_discrete(limits = c(hist_var, cgs_var), expand = c(0.05, 0.05)) +
                scale_fill_brewer(palette = "Set2", name = hist_var) +
                theme_minimal(base_size = 10) +
                theme(
                        panel.grid      = element_blank(),
                        legend.position = "bottom",
                        legend.title    = element_text(size = 8, face = "bold"),
                        legend.text     = element_text(size = 7),
                        legend.key.size = unit(0.3, "cm"),
                        plot.title      = element_text(face = "bold", size = 11, hjust = 0.5)
                ) +
                labs(y = "Samples", title = paste0(cohort_name, ": ", hist_var, " -> ", cgs_var))
        
        # Print saves the plot as a new page in the active PDF device
        print(p)
}

# --- Loop through cohorts and plot transitions ---
for (name in names(cohorts)) {
        cols <- colnames(pData(cohorts[[name]]))
        
        # 1. TCGA -> CGS
        if (all(c("subtypeCGS", "subtypeTCGA") %in% cols)) {
                plot_sankey_to_pdf(cohorts[[name]], "subtypeTCGA", "subtypeCGS", name)
        }
        
        # 2. ACRG -> CGS
        if (all(c("subtypeCGS", "subtypeACRG") %in% cols)) {
                plot_sankey_to_pdf(cohorts[[name]], "subtypeACRG", "subtypeCGS", name)
        }
        
        # 3. Special case: ACRG -> TCGA (Historical comparison)
        if (all(c("subtypeACRG", "subtypeTCGA") %in% cols)) {
                plot_sankey_to_pdf(cohorts[[name]], "subtypeTCGA", "subtypeACRG", name)
        }
}

# Close the PDF file device to save it
dev.off()

# generate a meta frame 
cohorts <- list(TCGA = dsetT, ACRG = dsetA, Sing = dsetSing, Yon = dsetYon)
all_meta <- data.frame()

for (name in names(cohorts)) {
        p_data <- pData(cohorts[[name]])
        # Ensure target columns exist (fill with NA if missing)
        for (col in c("subtypeCGS", "subtypeTCGA", "subtypeACRG")) {
                if (!col %in% colnames(p_data)) p_data[[col]] <- NA
        }
        
        df_tmp <- data.frame(
                Cohort  = name,
                CGS     = as.factor(p_data$subtypeCGS),
                TCGA    = as.factor(p_data$subtypeTCGA),
                ACRG    = as.factor(p_data$subtypeACRG),
                stringsAsFactors = FALSE
        )
        all_meta <- rbind(all_meta, df_tmp)
}
table(all_meta$CGS)
gs_counts <- table(all_meta$CGS[all_meta$TCGA == "GS"])

# 2. Display absolute numbers and percentages side-by-side
cbind(
        Samples = gs_counts,
        Percent = round(proportions(gs_counts) * 100, 1)
)
gs_distribution <- all_meta %>%
        filter(TCGA == "GS") %>%                   # Filter for GS subtype only
        group_by(Cohort, CGS) %>%                 # Group by cohort and new CGS subtype
        summarise(Count = n(), .groups = "drop") %>% 
        group_by(Cohort) %>%                      # Re-group by cohort to calculate relative pct
        mutate(Percent = round((Count / sum(Count)) * 100, 1)) %>%
        arrange(Cohort, CGS)%>%filter(CGS == "CGS1")                   # Order nicely by cohort and subtype
print(as.data.frame(gs_distribution))

make_combined_sankey <- function(df_counts, var_left, var_right, title_str) {
        ggplot(df_counts, aes(y = n, axis1 = .data[[var_left]], axis2 = .data[[var_right]])) +
                geom_alluvium(aes(fill = .data[[var_left]]), width = 1/6, alpha = 0.6, knot.pos = 0.4) +
                geom_stratum(width = 1/6, fill = "gray95", color = "gray50") +
                geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.0, fontface = "bold") +
                scale_x_discrete(limits = c(var_left, var_right), expand = c(0.05, 0.05)) +
                scale_fill_brewer(palette = "Set2") + theme_minimal(base_size = 9) +
                theme(panel.grid = element_blank(), legend.position = "none",
                      plot.title = element_text(face = "bold", size = 10, hjust = 0.5)) +
                labs(y = "Samples", title = title_str)
}
counts_cgs_tcga <- all_meta %>% select(CGS, TCGA) %>% na.omit() %>% count(CGS, TCGA)
counts_cgs_acrg <- all_meta %>% select(CGS, ACRG) %>% na.omit() %>% count(CGS, ACRG)
counts_acrg_tcga <- all_meta %>% select(ACRG, TCGA) %>% na.omit() %>% count(ACRG, TCGA)
counts_cgs_tcga

# Generate 3 Sankey Plots
s1 <- make_combined_sankey(counts_cgs_tcga, "TCGA", "CGS", "Combined: TCGA -> CGS")
s2 <- make_combined_sankey(counts_cgs_acrg, "ACRG", "CGS", "Combined: ACRG -> CGS")
s3 <- make_combined_sankey(counts_acrg_tcga, "TCGA", "ACRG", "Combined: TCGA -> ACRG")

library(patchwork)
s1

# 1. PDF im Hochformat öffnen (große Höhe, damit 3 Plots Platz haben)
pdf("data/consensus/Combined_Sankeys.pdf", width = 5, height = 11)

# 2. Plots untereinander stapeln mit dem "/" Operator
# patchwork sorgt automatisch dafür, dass alle Achsen exakt untereinander fluchten
print(s1 / s2 / s3)

# 3. Datei schließen
dev.off()

regT <- readRDS("data/regulons/TCGA_N499_TF_network.rds")
regA <- readRDS("data/regulons/ACRG_N300_TF_network.rds")
#----------------msViper-Analyse, not conducted over CGS types-----------------------------
library(viper)

msTCGA_TCGA <- run_msviper_subtypes_parallel(dsetT, 
                                             subtype_col = "subtypeTCGA", 
                                             tf_network = regTYap, 
                                             per = 1000, 
                                             target_subtype = NULL,
                                             selected_subtypes = NULL,
                                             min_samples = 10)

msCGS_ACRG <- run_msviper_subtypes_parallel(dsetA, 
                                            subtype_col = "subtypeCGS", 
                                            tf_network = regA, 
                                            per = 1000, 
                                            target_subtype = NULL,
                                            selected_subtypes = NULL,
                                            min_samples = 10)
msCGS_Sing <- run_msviper_subtypes_parallel(dsetSing, 
                                            subtype_col = "subtypeCGS", 
                                            tf_network = regT, 
                                            per = 1000, 
                                            target_subtype = NULL,
                                            selected_subtypes = NULL,
                                            min_samples = 10)
msCGS_Yon <- run_msviper_subtypes_parallel(dsetYon, 
                                           subtype_col = "subtypeCGS", 
                                           tf_network = regT, 
                                           per = 1000, 
                                           target_subtype = NULL,
                                           selected_subtypes = NULL,
                                           min_samples = 10)

#---------------------------Viper-Activitys-------------------------------------
library(viper)
viperTCGA <- viper(dsetT, regT)
viperACRG <- viper(dsetA, regT)
viperSing <- viper(dsetSing, regT)
viperYon <- viper(dsetYon, regT)



# check viper analysis=========================================================

library(Biobase)
library(dplyr)
library(ggplot2)
plot_viper_comparison <- function(v_set, gene_name, hist_col = "subtypeTCGA", hist_val = "GS") {
        
        if (!gene_name %in% rownames(exprs(v_set))) {
                stop(paste("Gene", gene_name, "not found in VIPER matrix!"))
        }
        
        # 1. Extract data and duplicate for both classification groups
        df_data <- pData(v_set) %>%
                mutate(Gene_Value = as.numeric(exprs(v_set)[gene_name, ])) %>%
                {bind_rows(
                        # CHANGED HERE: Group is now just hist_val (e.g., "GS") instead of paste0(hist_col, ": ", hist_val)
                        filter(., .data[[hist_col]] == hist_val) %>% mutate(Group = hist_val),
                        filter(., !is.na(subtypeCGS)) %>% mutate(Group = as.character(subtypeCGS))
                )} %>%
                # CHANGED HERE: Adjusted levels for correct X-axis sorting
                mutate(Group = factor(Group, levels = c(hist_val, paste0("CGS", 1:6))))
        
        # 2. Build the minimalist plot
        ggplot(df_data, aes(x = Group, y = Gene_Value, fill = Group)) +
                geom_boxplot(outlier.shape = NA) +
                geom_jitter(width = 0.2, alpha = 0.15, size = 0.8) +
                
                # Red diamond for the mean
                #stat_summary(fun = mean, geom = "point", shape = 18, size = 2.5, color = "darkred") +
                
                # Label mean text safely positioned slightly above the calculated mean value
                #stat_summary(fun = mean, geom = "text", aes(label = sprintf("μ=%.2f", after_stat(y))), 
                #             vjust = -1.0, size = 2.5, fontface = "bold", color = "black") +
                
                theme_minimal() +
                theme(legend.position = "none", panel.grid.major.x = element_blank()) +
                labs(title = paste(gene_name, "Activity"), x = NULL, y = "NES Score")
}

#--------------Plot viper comparison----------------------------------------
# plots for paper
plot_viper_comparison(v_set = viperTCGA, 
                      gene_name = "SALL4", 
                      hist_col = "subtypeTCGA", 
                      hist_val = "CIN")

library(patchwork)

# 1. Definiere deine 6 Wunsch-Proteine
myMRs <- c("ZCCHC24", "GRHL2", "ZEB1", "IRF6", "BNC2","HNF1A")

# 2. Generiere die Plots für alle 6 Proteine in einer Liste
plot_list <- lapply(myMRs, function(gene) {
        plot_viper_comparison(v_set = viperTCGA, 
                              gene_name = gene, 
                              hist_col = "subtypeTCGA", 
                              hist_val = "GS")
})

# 3. Ordne die Plots als 3x2-Raster im Plotfenster an
# wrap_plots kombiniert die Liste, ncol=2 erzwingt das 3x2 Layout
wrap_plots(plot_list, ncol = 2)





plot_gene_correlation_color(eset = viperYon, 
                            gen_x = "ZEB1", 
                            gen_y = "GRHL2",
                            subtyp_wert = "GS", 
                            subtyp_spalte = "subtypeTCGA",
                            #color_by = "p53",
                            #shape_by = "LAUREN",
                            title = "Aktivität")

mean_zeb1_gs <- pData(viper_combined) %>%
        mutate(ZEB1 = as.numeric(exprs(viper_combined)["ZEB1", ])) %>%
        filter(subtypeCGS == "CGS1") %>%
        summarise(Mean = mean(ZEB1, na.rm = TRUE)) %>%
        pull(Mean)

#------------YAP1 check---------------------------------------------------------
regT <- readRDS("data/regulons/TCGA_N499_TF_network.rds")
cotf_regT <- readRDS("data/regulons/COTF_network_TCGA.rds")
length(regT) #1457
"YAP1" %in% names(regT) #FALSE
"YAP1" %in% names(cotf_regT) # TRUE
regT$YAP1 <- cotf_regT$YAP1
length(regT) #1458
"YAP1" %in% names(tf_reg) #TRUE
saveRDS(regT, file = "data/regulons/TF_network_withYAP1.rds")

regTYap <- readRDS("data/regulons/TF_network_withYAP1.rds")


viperTCGA <- viper(dsetT, regTYap)
YAP1_plot <- plot_viper_comparison(v_set = viperTCGA, 
                                   gene_name = "YAP1", 
                                   hist_col = "subtypeTCGA", 
                                   hist_val = "GS")

YAP1_plot <- plot_viper_comparison(v_set = viperTCGA, 
                                   gene_name = "YAP1", 
                                   hist_col = "subtypeTCGA", 
                                   hist_val = "GS")

YAP1_corrplot <- plot_gene_correlation_color(eset = viperTCGA, 
                                             gen_x = "ZEB1", 
                                             gen_y = "YAP1",
                                             subtyp_wert = "CGS1", 
                                             subtyp_spalte = "subtypeCGS",
                                             #color_by = "p53",
                                             #shape_by = "LAUREN",
                                             title = "Aktivität")
wrap_plots(c(YAP1_plot, YAP1_corrplot), ncol = 2)

library(patchwork)

# 1. Definiere deine 6 Wunsch-Proteine
myMRs <- c("ZCCHC24", "GRHL2", "ZEB1", "IRF6", "BNC2","HNF1A")

# 2. Generiere die Plots für alle 6 Proteine in einer Liste
plot_list <- lapply(myMRsH, function(gene) {
        plot_viper_comparison(v_set = viperTCGA, 
                              gene_name = gene, 
                              hist_col = "subtypeTCGA", 
                              hist_val = "GS")
})

wrap_plots(plot_list, ncol = 2)



#-------------------statistical comparison GS vs. CGS1------------------

library(Biobase)
#------calc_viper_metrics function ()----------------------------------
calc_viper_metrics <- function(eset,
                               genes = NULL,
                               stat_type = c("median", "mean"),
                               group_col,
                               target_val,
                               other_vals = NULL) {
        
        # 1. Parameter validieren
        stat_type <- match.arg(stat_type)
        stat_fn <- if (stat_type == "median") median else mean
        
        nes_mat <- exprs(eset)
        meta <- pData(eset)
        
        if (!group_col %in% colnames(meta)) {
                stop(paste("Spalte", group_col, "nicht in pData(eset) gefunden."))
        }
        
        # 2. Gene filtern (falls angegeben)
        if (!is.null(genes)) {
                valid_genes <- intersect(genes, rownames(nes_mat))
                if (length(valid_genes) == 0) {
                        stop("Keines der angegebenen Gene wurde im ExpressionSet gefunden.")
                }
                if (length(valid_genes) < length(genes)) {
                        warning(paste(length(genes) - length(valid_genes), "Gene nicht im ExpressionSet gefunden."))
                }
                nes_mat <- nes_mat[valid_genes, , drop = FALSE]
        }
        
        # 3. Zielgruppe und Vergleichsgruppe definieren
        group_vec <- as.character(meta[[group_col]])
        idx_target <- which(group_vec %in% as.character(target_val))
        
        if (length(idx_target) == 0) {
                stop("Keine Proben für 'target_val' gefunden.")
        }
        
        if (is.null(other_vals)) {
                # Alle gültigen (nicht-NA) Proben außerhalb der Zielgruppe
                idx_other <- which(!is.na(group_vec) & !(group_vec %in% as.character(target_val)))
        } else {
                idx_other <- which(group_vec %in% as.character(other_vals))
        }
        
        if (length(idx_other) == 0) {
                stop("Keine Proben für die Vergleichsgruppe ('other_vals') gefunden.")
        }
        
        # 4. Kennzahlen pro Master Regulator (MR) berechnen
        res_list <- lapply(rownames(nes_mat), function(mr) {
                vals_target <- as.numeric(nes_mat[mr, idx_target])
                vals_other  <- as.numeric(nes_mat[mr, idx_other])
                
                # NAs entfernen, falls vorhanden
                vals_target <- vals_target[!is.na(vals_target)]
                vals_other  <- vals_other[!is.na(vals_other)]
                
                n1 <- length(vals_target)
                n2 <- length(vals_other)
                
                # Lageparameter & Delta-NES
                target_loc <- stat_fn(vals_target)
                other_loc  <- stat_fn(vals_other)
                delta_nes  <- target_loc - other_loc
                
                # Wilcoxon-Test für p-Wert und exakte AUROC
                wt <- wilcox.test(vals_target, vals_other, exact = FALSE)
                auroc <- as.numeric(wt$statistic) / (n1 * n2)
                # Exaktes Cliff's Delta (-1 bis +1)
                cliffs_delta <- 2 * auroc - 1
                data.frame(
                        MR = mr,
                        Target_NES = target_loc,
                        Other_NES = other_loc,
                        Delta_NES = delta_nes,
                        AUROC = auroc,
                        Cliffs_Delta = cliffs_delta,
                        P_value = wt$p.value,
                        stringsAsFactors = FALSE
                )
        })
        
        # 5. Zusammenführen & FDR berechnen
        res_df <- do.call(rbind, res_list)
        res_df$FDR <- p.adjust(res_df$P_value, method = "BH")
        
        # Spalten dynamisch nach mean/median benennen & P_value optional aufräumen
        col_prefix <- if (stat_type == "median") "Median" else "Mean"
        colnames(res_df)[2:3] <- c(paste0(col_prefix, "_NES_Target"), paste0(col_prefix, "_NES_Other"))
        
        # Nach absolutem Delta_NES sortieren
        res_df <- res_df[order(abs(res_df$Delta_NES), decreasing = TRUE), ]
        rownames(res_df) <- NULL
        
        return(res_df[, c("MR", paste0(col_prefix, "_NES_Target"), paste0(col_prefix, "_NES_Other"), "Delta_NES", "AUROC", "Cliffs_Delta", "FDR")])
}

check_GS <- calc_viper_metrics(
        eset = viper_combined,
        genes = NULL,
        stat_type = "median",
        group_col = "subtypeTCGA",
        target_val = "GS",
        other_vals = NULL # nimmt automatisch alle anderen Subtypen (GS1-GS4, GS6)
)

check_CGS1 <- calc_viper_metrics(
        eset = viper_combined,
        genes = NULL,
        stat_type = "median",
        group_col = "subtypeCGS",
        target_val = "CGS1",
        other_vals = NULL # nimmt automatisch alle anderen Subtypen (GS1-GS4, GS6)
)
View(subset(check_CGS1, MR %in% myMRs))
View(subset(check_GS, MR %in% myMRs))

GS_CGS1_comparison <- check_GS%>%left_join(check_CGS1, by = "MR")%>%
        select()

library(dplyr)
library(openxlsx)
library(flextable)

# 1. Beide Tabellen über 'MR' joinen und Spalten eindeutig benennen
comparison_df <- inner_join(
        check_CGS1,
        check_GS,
        by = "MR",
        suffix = c("_CGS1", "_GS")
) %>%
        # Optionale Differenz-Spalten für den schnellen direkten Vergleich ergänzen
        mutate(
                Diff_Delta_NES = Delta_NES_CGS1 - Delta_NES_GS,
                Diff_Cliffs_Delta = Cliffs_Delta_CGS1 - Cliffs_Delta_GS
        ) %>%
        # Nach Delta_NES_CGS1 absteigend sortieren
        arrange(desc(abs(Delta_NES_CGS1)))

# 2. Vollständige Tabelle (ungerundet) nach Excel exportieren
View(comparison_df)
write.xlsx(
        comparison_df,
        file = "results/viperCGS/Comparison_CGS1_vs_GS_cliffs_ratio.xlsx",
        sheetName = "VIPER_Comparison",
        rowNames = FALSE
)

# 3. Wesentliche Werte auswählen, runden und als Flextable formatieren
ft_data <- comparison_df %>%
        select(
                MR,
                `CGS1 ΔNES` = Delta_NES_CGS1,
                `GS ΔNES` = Delta_NES_GS,
                `CGS1 Cliff's δ` = Cliffs_Delta_CGS1,
                `GS Cliff's δ` = Cliffs_Delta_GS,
        ) %>%
        mutate(
                across(c(`CGS1 ΔNES`, `GS ΔNES`, `CGS1 Cliff's δ`, `GS Cliff's δ`), ~ round(.x, 2))
        )

# Flextable erstellen und publikationsreif stylen
ft <- flextable(subset(ft_data, MR %in% myMRs)) %>%
        theme_booktabs() %>%
        bold(part = "header") %>%
        align(j = 1, align = "left", part = "all") %>%
        align(j = 2:5, align = "right", part = "all") %>%
        autofit()

# Ausgabe im RStudio Viewer / Markdown
ft

#--------------km plots risk genes high vs. low---------------------------------

viperTCGA_s <- viper(dsetT, regTYap, method = "scale")
viperACRG_s <- viper(dsetA, regTYap, method = "scale")
viperSing_s <- viper(dsetSing, regTYap, method = "scale")
viperYon_s <- viper(dsetYon, regTYap, method = "scale")

colnames(pData(dsetT))
colnames(pData(dsetA))
colnames(pData(dsetSing))
colnames(pData(dsetYon))


# Harmonize clinical data

as.data.frame(pData(dsetSing)[1,])

library(Biobase)
library(dplyr)
library(tibble)

# 1. dsetT (TCGA)

clin_T <- pData(dsetT) %>%
        transmute(
                Sample_ID = gsub("-", ".", as.character(SAMPLE_ID)),
                Sex = as.character(SEX),
                AJCC = gsub("STAGE ", "", as.character(AJCC)),
                Age = as.numeric(AGE),
                OS_months = as.numeric(OS_MONTHS),
                OS_Status = as.numeric(OS_STATUS),
                Lauren = tolower(gsub("^GAC ", "", as.character(LAUREN))),
                subtypeACRG = as.character(subtypeACRG),
                subtypeTCGA = as.character(subtypeTCGA),
                subtypeCGS = as.character(subtypeCGS)
        ) %>%
        column_to_rownames("Sample_ID")
rownames(clin_T)
colnames(exprs(dsetT))
# Check (sollte jetzt TRUE ergeben)
identical(rownames(clin_T), colnames(exprs(dsetT)))


# 2. dsetA (ACRG)
clin_A <- pData(dsetA) %>%
        rownames_to_column(var = "Sample_ID") %>%
        transmute(
                Sample_ID,
                Sex = ifelse(gender == "M", "Male", ifelse(gender == "F", "Female", NA)),
                AJCC = as.character(ajcc_stage),
                Age = as.numeric(age),
                OS_months = as.numeric(OS_mo),
                OS_Status = as.numeric(OS_STATUS),
                Lauren = tolower(as.character(lauren)),
                subtypeACRG = as.character(subtypeACRG),
                subtypeTCGA = as.character(subtypeTCGA),
                subtypeCGS = as.character(subtypeCGS)
        )%>%
        column_to_rownames("Sample_ID")
dsetYon$
        # 3. dsetYon (Yonsei)
        library(dplyr)
library(tibble)

clin_Yon <- pData(dsetY) %>%
        rownames_to_column(var = "Row_ID_tmp") %>%
        transmute(
                Row_ID_tmp,
                Sex = case_when(
                        tolower(sex) == "male"   ~ "Male",
                        tolower(sex) == "female" ~ "Female",
                        TRUE                     ~ NA_character_
                ),
                AJCC = case_when(
                        t_stage == "T1" & n_stage %in% c("N0", "N1")       ~ "I",
                        t_stage == "T2" & n_stage == "N0"                  ~ "I",
                        t_stage == "T1" & n_stage %in% c("N2", "N3")       ~ "II",
                        t_stage == "T2" & n_stage %in% c("N1", "N2")       ~ "II",
                        t_stage == "T3" & n_stage %in% c("N0", "N1")       ~ "II",
                        t_stage == "T4" & n_stage == "N0"                  ~ "II",
                        t_stage == "T2" & n_stage == "N3"                  ~ "III",
                        t_stage == "T3" & n_stage %in% c("N2", "N3")       ~ "III",
                        t_stage == "T4" & n_stage %in% c("N1", "N2", "N3") ~ "III",
                        TRUE                                               ~ NA_character_
                ),
                Age         = as.numeric(age),
                OS_months   = as.numeric(os_time_mo),
                OS_Status   = as.numeric(os_censor),
                Lauren      = NA_character_,
                subtypeACRG = as.character(subtypeACRG),
                subtypeTCGA = as.character(subtypeTCGA),
                subtypeCGS  = as.character(subtypeCGS)
        ) %>%
        column_to_rownames("Row_ID_tmp")


colnames(pData(dsetYon))# ok
dim(exprs(dsetYon))#433

colnames(pData(dsetT)) # nok
colnames(clin_T)  #ok
dim(exprs(dsetT))#499
pData(dsetT) <- clin_T
colnames(pData(dsetA)) # ok
colnames(pData(dsetSing)) # ok
table(dsetSing$subtypeTCGA, useNA = "ifany")

# 4. dsetSing (Singapore)
clin_Sing <- pData(dsetSing) %>%
        rownames_to_column(var = "Sample_ID") %>%
        transmute(
                Sample_ID,
                Sex = as.character(gender),
                AJCC = as.character(as.roman(as.numeric(ajcc_stage))),
                Age = as.numeric(age_surgery),
                OS_months = as.numeric(os_mo),
                OS_Status = as.numeric(os_event),
                Lauren = tolower(as.character(lauren)),
                subtypeACRG = as.character(subtypeACRG),
                subtypeTCGA = as.character(subtypeTCGA),
                subtypeCGS = as.character(subtypeCGS)
        )%>%
        column_to_rownames("Sample_ID")

colnames(pData(dsetSing))

pData(dsetT)    <- clin_T
pData(dsetA)    <- clin_A
pData(dsetY)  <- clin_Yon
pData(dsetSing) <- clin_Sing


dsetYon_sub <- dsetYonsei2[, dsetYonsei2$geo_accession == "GSE84433"]


table(pData(dsetYon_sub)$subtypeTCGA, useNA = "ifany")
saveRDS(dsetYon_sub, "paper/exprData/dsetYonsei_subtypes_N357_GSE84433.rds")

saveRDS(dsetSing2, "paper/exprData/dsetSing_subtypes_N192_GSE15459.rds")


saveRDS(dsetT, "paper/exprData/dsetTCGA_subtypes_N499.rds")
saveRDS(dsetA, "paper/exprData/dsetACRG_subtypes_N300.rds")
dim(dsetA)
clin_

viperTCGA_s <- viper(dsetT, regTYap, method = "scale")
viperACRG_s <- viper(dsetA, regTYap, method = "scale")
viperSing_s <- viper(dsetSing, regTYap, method = "scale")
viperYon_s <- viper(dsetYon, regTYap, method = "scale")



library(survminer)

add_risk_group <- function(eset, gene, method = c("median", "optimal")) {
        method <- match.arg(method)
        
        # Prüfen, ob das Gen in der VIPER-Matrix vorhanden ist
        if (!gene %in% rownames(exprs(eset))) {
                stop(paste("Gen", gene, "wurde nicht im ExpressionSet gefunden!"))
        }
        
        # VIPER-Aktivitätswerte (NES) für das Gen extrahieren
        scores <- as.numeric(exprs(eset)[gene, ])
        pd <- pData(eset)
        pd[[paste0(gene, "_score")]] <- scores
        
        # Cut-off bestimmen
        if (method == "median") {
                cutoff <- median(scores, na.rm = TRUE)
        } else if (method == "optimal") {
                # Optimaler Cut-off basierend auf OS_months und OS_Status (mit minprop = 0.2 gegen zu kleine Gruppen)
                tmp_df <- data.frame(
                        OS_months = pd$OS_months,
                        OS_Status = pd$OS_Status,
                        score = scores
                )
                res.cut <- surv_cutpoint(tmp_df, time = "OS_months", event = "OS_Status", variables = "score", minprop = 0.2)
                cutoff <- res.cut$cutpoint$cutpoint
        }
        
        # Klassifikation in "Low" und "High" (Low als Referenz-Level für Plots/Cox-Modelle)
        group_vec <- ifelse(scores >= cutoff, "High", "Low")
        pd[[paste0(gene, "_group")]] <- factor(group_vec, levels = c("Low", "High"))
        
        pData(eset) <- pd
        return(eset)
}
colnames(pData(viperTCGA_s))
myGene <- "ZCCHC24"

viperACRG_s_plot <- add_risk_group(viperACRG_s, myGene, "median")

plot_km(
        data   = pData(viperACRG_s_plot),
        zeit   = "OS_months",
        status = "OS_Status",
        group  = paste0(myGene, "_group"),
        title  = paste0("ACRG - ", myGene)
)

#-------------------------Plot Generation 4 cohorts + pooled + TCGA w/o EAC
# part A) - define myGene, cohortlist 
library(Biobase)
library(survminer)
library(survival)

# 1. Parameter festlegen
risk_gene <- "ZCCHC24"      # z.B. "MYC" oder "FOXM1"
split_method <- "median"     # "median" oder "optimal"

# Liste deiner 4 VIPER-ExpressionSets
viper_list <- list(
        TCGA_EAC = viperTCGA_eac,
        TCGA_GAC = viperTCGA_gac,
        ACRG      = viperACRG_s,
        Yonsei    = viperYon_s,
        Singapore = viperSing_s
)

# 2. High/Low-Klassifikation hinzufügen & deine plot_km()-Funktion aufrufen
km_plots <- lapply(names(viper_list), function(cohort_name) {
        
        # Gruppe in pData berechnen (nutzt unsere Funktion von vorhin)
        eset_updated <- add_risk_group(viper_list[[cohort_name]], gene = risk_gene, method = split_method)
        
        # Name der erzeugten Gruppenspalte (z.B. "MYC_group")
        group_col <- paste0(risk_gene, "_group")
        
        # Deine plot_km()-Funktion aufrufen
        plot_km(
                data   = pData(eset_updated),
                zeit   = "OS_months",
                status = "OS_Status",
                group  = group_col,
                title  = paste0(cohort_name, " - ", risk_gene, "")#, split_method, ")")
        )
})

names(km_plots) <- names(viper_list)
# part B) - pooled survival 4 cohorts--------------------------------------------
viper_list <- list(
        #TCGA_incl_EAC = viperTCGA_s,
        TCGA_GAC_only = viperTCGA_gac,
        ACRG      = viperACRG_s,
        Yonsei    = viperYon_s,
        Singapore = viperSing_s
)
library(dplyr)
risk_gene <- "ZCCHC24"
# 1. Je Kohorte High/Low berechnen und klinische Tabellen extrahieren
pooled_clin <- lapply(names(viper_list), function(cohort_name) {
        
        # Klassifikation innerhalb der jeweiligen Kohorte durchführen
        eset_updated <- add_risk_group(viper_list[[cohort_name]], gene = risk_gene, method = split_method)
        
        # pData extrahieren und Kohorten-Namen als Spalte ergänzen
        pData(eset_updated) %>%
                mutate(Cohort = cohort_name)
}) %>%
        bind_rows()

# Kurzer Check der Gesamt-Gruppengrößen
table(pooled_clin$Cohort, pooled_clin[[paste0(risk_gene, "_group")]])

# 2. Gepoolten Kaplan-Meier-Plot mit deiner bestehenden Funktion zeichnen
pooled_km <- plot_km(
        data   = pooled_clin,
        zeit   = "OS_months",
        status = "OS_Status",
        group  = paste0(risk_gene, "_group"),
        title  = paste0("Pooled over 4 cohorts - ", risk_gene)#, " (", split_method, ")")
)
genes_fig4
# part C) Join plots and arrange
km_plots$Pooled <- pooled_km
arrange_ggsurvplots(km_plots, print = TRUE, ncol = 2, nrow = 3)

#------------Subset Analysis-----------------------------------------------------
# 1. Subset erstellen (alle Samples behalten, die NICHT "eac" sind)
viperTCGA_gac <- viperTCGA_s[, viperTCGA_s$Lauren != "eac" | is.na(viperTCGA_s$Lauren)]

# Kurzer Check der Gruppengrößen
table(viperTCGA_gac$Lauren, useNA = "ifany")
myGene <- "ZCCHC24"
# 2. High/Low-Klassifikation auf dem gefilterten Subset berechnen
viperTCGA_gac <- add_risk_group(viperTCGA_gac, myGene, "median")

# 3. Plot erstellen
plot_km(
        data   = pData(viperTCGA_gac),
        zeit   = "OS_months",
        status = "OS_Status",
        group  = paste0(myGene, "_group"),
        title  = paste0("TCGA (ohne EAC) - ", myGene)
)

# GS only-----------
viperTCGA_GS <- viperTCGA_s[, !is.na(viperTCGA_s$subtypeTCGA) & viperTCGA_s$subtypeTCGA == "GS"]
viperACRG_GS <- viperACRG_s[, !is.na(viperACRG_s$subtypeTCGA) & viperACRG_s$subtypeTCGA == "GS"]
viperYon_GS  <- viperYon_s[,  !is.na(viperYon_s$subtypeTCGA)  & viperYon_s$subtypeTCGA  == "GS"]
viperSing_GS <- viperSing_s[, !is.na(viperSing_s$subtypeTCGA) & viperSing_s$subtypeTCGA == "GS"]

# 1. Parameter festlegen
risk_gene <- "ZCCHC24"      # z.B. "MYC" oder "FOXM1"
split_method <- "median"     # "median" oder "optimal"

# Liste deiner 4 VIPER-ExpressionSets
viper_list_GS <- list(
        TCGA      = viperTCGA_GS,
        ACRG    = viperACRG_GS,
        Yonsei    = viperYon_GS,
        Singapore = viperSing_GS
)

# 2. High/Low-Klassifikation hinzufügen & deine plot_km()-Funktion aufrufen
km_plots <- lapply(names(viper_list_GS), function(cohort_name) {
        
        # Gruppe in pData berechnen (nutzt unsere Funktion von vorhin)
        eset_updated <- add_risk_group(viper_list_GS[[cohort_name]], gene = risk_gene, method = split_method)
        
        # Name der erzeugten Gruppenspalte (z.B. "MYC_group")
        group_col <- paste0(risk_gene, "_group")
        
        # Deine plot_km()-Funktion aufrufen
        plot_km(
                data   = pData(eset_updated),
                zeit   = "OS_months",
                status = "OS_Status",
                group  = group_col,
                title  = paste0(cohort_name, "- ", risk_gene, " - GS Only")#, split_method, ")")
        )
})

names(km_plots) <- names(viper_list)

# 3. Alle 4 Plots als 2x2-Raster nebeneinander anzeigen
arrange_ggsurvplots(km_plots, print = TRUE, ncol = 2, nrow = 2)

#-------------------------KM Plots pooled---------------------------------------
library(dplyr)
library(Biobase)
viper_list <- list(
        #TCGA_incl_EAC = viperTCGA_s,
        TCGA_GAC_only = viperTCGA_gac,
        ACRG      = viperACRG_s,
        Yonsei    = viperYon_s,
        Singapore = viperSing_s
)

# 1. Je Kohorte High/Low berechnen und klinische Tabellen extrahieren
pooled_clin <- lapply(names(viper_list), function(cohort_name) {
        
        # Klassifikation innerhalb der jeweiligen Kohorte durchführen
        eset_updated <- add_risk_group(viper_list[[cohort_name]], gene = risk_gene, method = split_method)
        
        # pData extrahieren und Kohorten-Namen als Spalte ergänzen
        pData(eset_updated) %>%
                mutate(Cohort = cohort_name)
}) %>%
        bind_rows()

# Kurzer Check der Gesamt-Gruppengrößen
table(pooled_clin$Cohort, pooled_clin[[paste0(risk_gene, "_group")]])

# 2. Gepoolten Kaplan-Meier-Plot mit deiner bestehenden Funktion zeichnen
pooled_km <- plot_km(
        data   = pooled_clin,
        zeit   = "OS_months",
        status = "OS_Status",
        group  = paste0(risk_gene, "_group"),
        title  = paste0("Pooled over 4 cohorts - ", risk_gene)#, " (", split_method, ")")
)

pooled_km

#-------------- Cox- Regression über Risk-Gene high / low-------------------------
library(Biobase)
library(dplyr)
library(survival)

calc_cox_hr <- function(viper_list, gene, method = c("median", "optimal"), include_pooled = TRUE) {
        method <- match.arg(method)
        group_col <- paste0(gene, "_group")
        
        # 1. Einzelne Kohorten berechnen
        res_list <- lapply(names(viper_list), function(cohort_name) {
                
                # High vs. Low je Kohorte klassifizieren
                eset_upd <- add_risk_group(viper_list[[cohort_name]], gene = gene, method = method)
                df <- pData(eset_upd)
                
                # Cox-Modell rechnen (Low ist Referenz, zeigt also Risiko von High vs. Low)
                fml <- as.formula(paste0("Surv(OS_months, OS_Status) ~ ", group_col))
                fit <- coxph(fml, data = df)
                s <- summary(fit)
                
                data.frame(
                        Cohort   = cohort_name,
                        N_total  = fit$n,
                        N_events = fit$nevent,
                        HR       = round(s$conf.int[1, "exp(coef)"], 2),
                        CI_lower = round(s$conf.int[1, "lower .95"], 2),
                        CI_upper = round(s$conf.int[1, "upper .95"], 2),
                        p_value  = signif(s$coefficients[1, "Pr(>|z|)"], 3),
                        stringsAsFactors = FALSE
                )
        })
        
        res_df <- bind_rows(res_list)
        
        # 2. Optional: Gepooltes, stratifiziertes Cox-Modell ergänzen
        if (include_pooled) {
                pooled_df <- lapply(names(viper_list), function(cohort_name) {
                        eset_upd <- add_risk_group(viper_list[[cohort_name]], gene = gene, method = method)
                        pData(eset_upd) %>% mutate(Cohort = cohort_name)
                }) %>% bind_rows()
                
                fml_pooled <- as.formula(paste0("Surv(OS_months, OS_Status) ~ ", group_col, " + strata(Cohort)"))
                fit_p <- coxph(fml_pooled, data = pooled_df)
                s_p <- summary(fit_p)
                
                pooled_row <- data.frame(
                        Cohort   = "Pooled (stratified)",
                        N_total  = fit_p$n,
                        N_events = fit_p$nevent,
                        HR       = round(s_p$conf.int[1, "exp(coef)"], 2),
                        CI_lower = round(s_p$conf.int[1, "lower .95"], 2),
                        CI_upper = round(s_p$conf.int[1, "upper .95"], 2),
                        p_value  = signif(s_p$coefficients[1, "Pr(>|z|)"], 3),
                        stringsAsFactors = FALSE
                )
                
                res_df <- bind_rows(res_df, pooled_row)
        }
        
        return(res_df)
}
viper_list_GS <- list(
        TCGA      = viperTCGA_GS,
        ACRG      = viperACRG_GS,
        Yonsei    = viperYon_GS,
        Singapore = viperSing_GS
)



# Parameter definieren und los
library(survival)
calc_cox_hr(
        viper_list = viper_list,
        gene       = "ZEB1",
        method     = "median"
)


plot_viper_gene_boxplot(viperTCGA_s, gene_name = "ZEB1", "subtypeTCGA")


calc_cox_by_group <- function(viper_list, gene, split_col, method = c("median", "optimal"), min_n = 10) {
        method <- match.arg(method)
        group_col <- paste0(gene, "_group")
        
        res_list <- lapply(names(viper_list), function(cohort_name) {
                eset <- viper_list[[cohort_name]]
                
                if (!split_col %in% names(pData(eset))) {
                        return(NULL)
                }
                
                # Alle gültigen Ausprägungen der Subgruppen-Spalte finden (ohne NA)
                subgroups <- sort(unique(na.omit(as.character(pData(eset)[[split_col]]))))
                
                sub_res <- lapply(subgroups, function(sg) {
                        # Auf die jeweilige Subgruppe filtern
                        eset_sub <- eset[, !is.na(pData(eset)[[split_col]]) & as.character(pData(eset)[[split_col]]) == sg]
                        
                        # Abbruch bei zu kleiner Fallzahl
                        if (ncol(eset_sub) < min_n) return(NULL)
                        
                        # High/Low innerhalb der Subgruppe bestimmen
                        eset_sub <- tryCatch(
                                add_risk_group(eset_sub, gene = gene, method = method),
                                error = function(e) NULL
                        )
                        if (is.null(eset_sub)) return(NULL)
                        
                        df <- pData(eset_sub)
                        
                        # Prüfen, ob beide Gruppen vorhanden sind und genug Events vorliegen
                        if (length(unique(na.omit(df[[group_col]]))) < 2 || sum(df$OS_Status, na.rm = TRUE) < 3) {
                                return(NULL)
                        }
                        
                        fml <- as.formula(paste0("Surv(OS_months, OS_Status) ~ ", group_col))
                        fit <- tryCatch(coxph(fml, data = df), error = function(e) NULL)
                        if (is.null(fit)) return(NULL)
                        
                        s <- summary(fit)
                        
                        data.frame(
                                Cohort   = cohort_name,
                                Subgroup = sg,
                                N_total  = fit$n,
                                N_events = fit$nevent,
                                HR       = round(s$conf.int[1, "exp(coef)"], 2),
                                CI_lower = round(s$conf.int[1, "lower .95"], 2),
                                CI_upper = round(s$conf.int[1, "upper .95"], 2),
                                p_value  = signif(s$coefficients[1, "Pr(>|z|)"], 3),
                                stringsAsFactors = FALSE
                        )
                })
                
                bind_rows(sub_res)
        })
        
        bind_rows(res_list)
}

# Nach ACRG-Subtypen über alle 4 Kohorten
viperTCGA_eac <- viperTCGA_s[, viperTCGA_s$Lauren == "eac"]
viper_list <- list(
        TCGA_EAC = viperTCGA_eac,
        TCGA_GAC = viperTCGA_gac,
        TCGA    = viperTCGA_s,
        ACRG      = viperACRG_s,
        Singapore = viperSing_s,
        Yonsei    = viperYon_s
)
dset_list <- list(
        TCGA = dsetT, 
        ACRG = dsetA,
        Singapore = dsetSing,
        Yonsei = dsetYon
)

cox_gene_X <- calc_cox_by_group(viper_list, gene = "ZCCHC24", split_col = "subtypeTCGA", method = "median")
print(cox_gene_X)

# Nach Lauren-Klassifikation (überspringt Yonsei automatisch, da dort Lauren = NA)
cox_lauren <- calc_cox_by_group(viper_list, gene = "YAP1", split_col = "Lauren", method = "median")
print(cox_lauren)


#--------scan Genes by group for cox hazard ratio............---------
# Gen-Liste definieren (z.B. Hippo-Pathway-Kandidaten)
my_genes <- c(myMRs, "YAP1")

viper_list <- lapply(viper_list, function(x) {
        x$all <- "all"
        return(x)
})


# Nach den signifikantesten kontinuierlichen Treffern sortieren
View(res_tcga_sub %>%
#             filter(Gene == "ZCCHC24")%>%
        arrange(Gene, Cohort) %>%
        print(n = 20)
)

# Multivariat adjustiert für Alter, Geschlecht und AJCC-Stadium
res_uni <- scan_genes_by_group(
        viper_list = viper_list,
        genes      = my_genes,
        split_col  = "subtypeTCGA",
        covariates = NULL, #c("Age", "Sex", "AJCC"),
        method     = "median"
)

res_multi <- res_uni <- scan_genes_by_group(
        viper_list = viper_list,
        genes      = my_genes,
        split_col  = "subtypeTCGA",
        covariates = c("Age", "Sex", "AJCC"),
        method     = "median"
)
explist <- list(viper_cox_multi = res_multi,
                viper_cox_uni = res_uni,
                pooled_clin = pooled_clin)
library(openxlsx)
write.xlsx(explist,         ,
        file = "results/viperGeneAnalysis/Cox_EMT_genes_bysubtype.xlsx",
        rowNames = FALSE
)

#1. Direkt das ExpressionSet auf CIN filtern (Matrix + Metadaten bleiben synchron)
viperTCGA_cin <- viperTCGA_s[, !is.na(viperTCGA_s$subtypeTCGA) & viperTCGA_s$subtypeTCGA == "CIN"]

# 2. Neue Vergleichsspalte "CIN_Group" (EAC-CIN vs. GAC-CIN) in pData ergänzen
pData(viperTCGA_cin) <- pData(viperTCGA_cin) %>%
        mutate(
                CIN_Group = case_when(
                        !is.na(Lauren) & tolower(Lauren) == "eac" ~ "EAC-CIN",
                        TRUE ~ "GAC-CIN"
                )
        )


plot_viper_gene_boxplot(viperTCGA_cin, "ZCCHC24", "CIN_Group")
table(viperTCGA_eac$subtypeTCGA)
#----------------Pooled KM -----------------------------------------------------
plot_km(
        data   = pooled_clin,
        zeit   = "OS_months",
        status = "OS_Status",
        group  = "subtypeACRG",
        title  = "Pooled Survival 4 cohorts by subtype"
)
table(pooled_clin$subtypeCGS)


t.test(exprs(viperTCGA_cin)["ZEB1", ] ~ viperTCGA_cin$CIN_Group)


#---------------------combine ms_viper_objects--------------------

library(Biobase)
library(dplyr)

combine_viper_list <- function(viper_list, scale_per_cohort = TRUE) {
        
        # 1. Gemeinsame Regulatoren über alle Objekte finden
        common_genes <- Reduce(intersect, lapply(viper_list, rownames))
        
        # 2. Expressionsmatrizen extrahieren, angleichen und verbinden
        expr_list <- lapply(viper_list, function(eset) {
                mat <- exprs(eset)[common_genes, , drop = FALSE]
                if (scale_per_cohort) {
                        mat <- t(scale(t(mat)))
                }
                return(mat)
        })
        pooled_exprs <- do.call(cbind, expr_list)
        
        # 3. Klinische Daten (pData) verbinden & Spalte "Cohort" ergänzen
        pdata_list <- lapply(names(viper_list), function(cohort_name) {
                pData(viper_list[[cohort_name]]) %>%
                        mutate(Cohort = cohort_name)
        })
        pooled_pdata <- bind_rows(pdata_list)
        
        # Zeilennamen von pData exakt mit Spaltennamen der Matrix abgleichen
        rownames(pooled_pdata) <- colnames(pooled_exprs)
        
        # 4. Neues Gesamt-ExpressionSet zurückgeben
        ExpressionSet(
                assayData = pooled_exprs,
                phenoData = AnnotatedDataFrame(pooled_pdata)
        )
}
# Liste definieren (z.B. mit TCGA ohne EAC)
viper_list <- list(
        TCGA      = viperTCGA_s,
        ACRG      = viperACRG_s,
        Yonsei    = viperYon_s,
        Singapore = viperSing_s
)

# Kombinieren
viper_pooled <- combine_viper_list(viper_list)


# Kurzer Check
dim(viper_pooled)
table(viper_pooled$Cohort)

#--QC für viper_pooled---------------

par(mfrow = c(1, 2))
plot_cohort_pca(viper_pooled, "subtypeACRG", title = "PCA by subtype")
plot_cohort_pca(viper_pooled, "subtypeCGS", title = "PCA by cohort")
par(mfrow = c(1, 1))


#-----------------------------------------

#----Survival-Analysis on pooled Viper-Dset----------------------
myGene <- "ZCCHC24"
myGenes<- c("ZCCHC24", "ZEB1", "BNC2", "GRHL2", "IRF6", "HNF1A")
plot_km(
        data   = pData(add_risk_group(viper_pooled, "ZCCHC24", "median")),
        zeit   = "OS_months",
        status = "OS_Status",
        group  = group_col <- paste0(myGene, "_group"),
        title  = paste0("VIPER 4 cohorts- ", myGene)) #, split_method, ")")

plot_km(
        data   = pData(add_risk_group(viper_pooled, "ZCCHC24", "median")),
        zeit   = "OS_months",
        status = "OS_Status",
        group  = group_col <- paste0(myGene, "_group"),
        title  = paste0("VIPER 4 cohorts- ", myGene)) #, split_method, ")")

Pooled_Cox_HRs <- scan_genes_by_group(list(pooled = viper_pooled), myGenes, 
                                      covariates = c("Age", "Sex", "AJCC"),
                                      split_col= "subtypeTCGA", method = "median")

Pooled_Cox_HRs_uni <- scan_genes_by_group(list(pooled = viper_pooled), myGenes, 
                                         # covariates = c("Age", "Sex", "AJCC"),
                                          split_col= "subtypeTCGA", method = "median")
library(openxlsx)
explist$pooled_viper <- Pooled_Cox_HRs
explist$pooledviper_Uni <- Pooled_Cox_HRs_uni
write.xlsx(explist,         ,
           file = "results/viperGeneAnalysis/Cox_EMT_genes_bysubtype.xlsx",
           rowNames = FALSE
)




library(Biobase)
library(survival)

# 1. Gen und optionalen Subtyp wählen
gene <- "YAP1"
df <- pData(viper_pooled)
df$score <- as.numeric(exprs(viper_pooled)[gene, ])

# Optional: Auf einen bestimmten Subtyp filtern (z.B. "CIN" oder "MSI" – für alle einfach auskommentieren)
df <- subset(df, subtypeTCGA == "CIN")

# 2. Kontinuierliches Cox-Modell (stratifiziert nach Kohorte + klinische Confounder)
fit_cont <- coxph(Surv(OS_months, OS_Status) ~ score + Age + Sex + AJCC, data = df)
summary(fit_cont)

# 3. Binäres Cox-Modell (Median-Split in Low vs. High)
df$group <- factor(ifelse(df$score >= median(df$score, na.rm = TRUE), "High", "Low"), levels = c("Low", "High"))
fit_bin <- coxph(Surv(OS_months, OS_Status) ~ group + Age + Sex + AJCC + strata(Cohort), data = df)
summary(fit_bin)


library(ggplot2)
library(dplyr)

# This function plots a dotplot 

# Aufruf:

Pooled_Cox_HRs$Gene <- factor(Pooled_Cox_HRs$Gene, levels = rev(myGenes))

p1 <- plot_cox_dotplot(Pooled_Cox_HRs, use_fdr = FALSE, title = "EMT Checkpoint MRs")
p2 <- plot_viper_gene_boxplot(viper_pooled, "ZCCHC24", "subtypeTCGA", valid_categories = c("CIN", "EBV", "GS", "MSI"))

p1 + p2

library(ggplot2)
library(dplyr)

#------------KM Plots für alle EMT-Gene-----------------------------------------


myGenes <- c("ZCCHC24", "ZEB1", "BNC2", "GRHL2", "IRF6", "HNF1A")

library(survminer)
km_plots <- lapply(myGenes, function(gene) {
        dset_tmp <- add_risk_group(viper_pooled, gene, "median")
        
        plot_km(
                data   = pData(dset_tmp),
                zeit   = "OS_months",
                status = "OS_Status",
                group  = paste0(gene, "_group"),
                title  = paste0("VIPER pooled 4 cohorts - ", gene)
        )
})
arrange_ggsurvplots(km_plots, ncol = 2, nrow = 3)
