# ==============================================================================
# 04_Figures_Tables_Paper.R
# Tabellen + Abbildungen (Tab 1, Fig 1-7). Input: exprData/, rawData/regulons, VIPER/, msviper_big.
# Output: output/paperPlots.rds (wird von manuscript/*.qmd gelesen)
# ==============================================================================
source("paper/00_Setup.R")
source("paper/02_Functions_Paper.R")

# Bestehende Plot-Sammlung laden (wird kapitelweise ergänzt und gespeichert)
paperPlots <- if (file.exists(FILES$paperPlots)) readRDS(FILES$paperPlots) else list()

#1-------------- Chapter 1: Cohorts presentation--------------
dsetTall <- readRDS(FILES$TCGA)
dsetA <- readRDS(FILES$ACRG)
dsetY <- readRDS(FILES$Yonsei)
dsetS <- readRDS(FILES$Singapore)
library(Biobase)
regT <- readRDS(FILES$regT)
regA <- readRDS(FILES$regA)
library(dplyr)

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
table(dsetY$subtypeACRG)
# combine clinical data
clin_combined <- lapply(names(dset_list), function(cohort_name) {
        df <- pData(dset_list[[cohort_name]])
        
        df %>%
                mutate(
                        Cohort    = cohort_name,
                        Sample_ID = rownames(df),
                        Lauren    = tools::toTitleCase(na_if(Lauren, "nos"))
                ) %>%
                rename(
                        TCGA = subtypeTCGA,
                        ACRG = subtypeACRG,
                        CGS  = subtypeCGS
                )        
}) %>% 
        bind_rows() %>% 
        mutate(
                # Vereinheitlichung der Schreibweise auf - / +
                ACRG = recode(
                        as.character(ACRG),
                        "MSS/TP53neg" = "MSS/TP53-",
                        "MSS/TP53pos" = "MSS/TP53+"
                ),
                # Feste Reihenfolge für alle Tabellen & Plots (von oben nach unten / links nach rechts)
                Lauren = factor(Lauren, levels = c("Diffuse", "Mixed", "Intestinal")),
                TCGA   = factor(TCGA,   levels = c("GS", "CIN", "MSI", "EBV")),
                ACRG   = factor(ACRG,   levels = c("EMT", "MSS/TP53-", "MSS/TP53+", "MSI")),
                CGS    = factor(CGS,    levels = paste0("CGS", 1:6))
        )


View(clin_combined)

#1.1 T01 table one: gives overview about the 4 cohorts of STAD samples-------------
library(dplyr)
library(gtsummary)
library(flextable)

T01_ft_table1 <- clin_combined %>%
        select(Cohort, Age, Sex, AJCC, Lauren, TCGA, ACRG, CGS, OS_months, OS_Status) %>%
        tbl_summary(
                by = Cohort,
                statistic = list(
                        all_continuous()  ~ "{median} ({p25}–{p75})",
                        all_categorical() ~ "{n} ({p}%)"
                ),
                digits = all_continuous() ~ 1,
                missing_text = "Not available",
                label = list(
                        Age       ~ "Age (years)",
                        AJCC      ~ "AJCC Stage",
                        Lauren    ~ "Lauren Classification",
                        TCGA      ~ "TCGA Subtype",
                        ACRG      ~ "ACRG Subtype",
                        CGS       ~ "CGS Subtype",
                        OS_months ~ "Overall Survival (months)",
                        OS_Status ~ "Events (Deceased)"
                )
        ) %>%
        add_overall(last = FALSE) %>%
        #add_p() %>%
        bold_labels() %>%
        as_flex_table() %>%
        theme_booktabs() %>%
        fontsize(size = 9, part = "all") %>%
        autofit()

# Im RStudio Viewer anzeigen:
T01_ft_table1

#paperPlots <- list(T01_Table1 = T01_ft_table1)
paperPlots$T01_Table1 <- T01_ft_table1
# save_as_docx(ft_table1, path = "Table1_Patient_Characteristics.docx")
ft_grob <- gen_grob(T01_ft_table1, fit = "fixed", scaling = "full")

library(ggplot2)
# Mit ggsave in beliebiger Größe (hier z. B. 10 x 14 Zoll) speichern
ggsave(
        filename = file.path(PATHS$output, "Table1_Patient_Characteristics.png"),
        plot     = ggplot() + annotation_custom(ft_grob) + theme_void(),
        width    = 10,
        height   = 14,
        dpi      = 300,
        bg       = "white"
)

# 1.2 Sankey diagrams for subtye classification---------------------------------

library(patchwork)
library(ggalluvial)
# Beispiel für 6 Sankey-Plots
s1 <- plot_sankey_pair(clin_combined, "TCGA",   "ACRG", title = "TCGA vs. ACRG")
s2 <- plot_sankey_pair(clin_combined, "TCGA",   "CGS",  title = "TCGA vs. CGS")
s3 <- plot_sankey_pair(clin_combined, "ACRG",   "CGS",  title = "ACRG vs. CGS")
s4 <- plot_sankey_pair(clin_combined, "Lauren", "TCGA", title = "Lauren vs. TCGA")
s5 <- plot_sankey_pair(clin_combined, "Lauren", "ACRG", title = "Lauren vs. ACRG")
s6 <- plot_sankey_pair(clin_combined, "Lauren",   "CGS", title = "Lauren vs. CGS")

# In 2 Zeilen x 3 Spalten anordnen + Panel-Labels (A-F) für das Paper
fig1 <- wrap_plots(s1, s2, s3, s4, s5, s6, ncol = 3, nrow = 2) +
        plot_annotation(tag_levels = "A")
(s1 + s2 + s3) / (s4 + s5 + s6) +
        plot_annotation(tag_levels = "A")
paperPlots$fig1_sankeys <- fig1
saveRDS(paperPlots, FILES$paperPlots)
#2-------------- Chapter 2: Subtype survival analysis---------
# Generate KM plots for all three systems using your custom function
km_tcga <- plot_km(
        data   = clin_combined,
        zeit   = "OS_months",
        status = "OS_Status",
        group  = "TCGA",
        title  = "TCGA Subtypes (Pooled)"
)

km_acrg <- plot_km(
        data   = clin_combined,
        zeit   = "OS_months",
        status = "OS_Status",
        group  = "ACRG",
        title  = "ACRG Subtypes (Pooled)"
)

km_cgs <- plot_km(
        data   = clin_combined,
        zeit   = "OS_months",
        status = "OS_Status",
        group  = "CGS",
        title  = "CGS Subtypes (Pooled)"
)

t03_km_chart <- (km_tcga$plot + km_acrg$plot + km_cgs$plot) +
                plot_annotation(tag_levels = "A")

# Generate forest plots for different subtypes for mesenchymal subypes vs. others
# 
library(survival)
forest_df <- calc_forest_cox(clin_combined, 
                             targets = c(TCGA = "GS", ACRG = "EMT", CGS = "CGS1"))
t03_forest_plot <- plot_forest_cox(forest_df)
t03_complete <- t03_km_chart / t03_forest_plot + plot_annotation(tag_levels = "A")
paperPlots$t03_clinical_survival <- t03_complete
paperPlots$T03_clinical_survival <- t03_complete


#3-------------- Chapter 3: msViper analysis------------------
msVIPER_by_subtypeTCGA <- readRDS(file.path(PATHS$msviper_big, "msVIPER_by_subtypeTCGA.rds"))
msGS<-msVIPER_by_subtypeTCGA$GS
subtypes <- c("GS", "CIN", "MSI", "EBV")
cohort_sizes <- c(TCGA = 420, ACRG = 300, Yonsei = 357, Singapore = 192)
myGenes <- c("ZCCHC24", "ZEB1", "BNC2", "GRHL2", "IRF6", "HNF1A")   # Kandidaten (Highlight)

cox_msviper_list <- readRDS(FILES$cox_msviper)   # aus 03

# GS vs. Rest je Kohorte (aus 03, Abschnitt "GS-Kohortenvergleich"); u. a. für Fig. 7
msVIPER_GS  <- readRDS(file.path(PATHS$viper, "msVIPER_GS_cohorts.rds"))
meta_GS     <- combine_msviper_stouffer(msVIPER_GS, cohort_sizes, min_cohorts = 3)

# 3.1 GS-Analysis over 4 cohorts-------------------------------------------------
View(msSummary_GS)
msSummary_GS <- combine_msviper_stouffer(msGS, 
                                         cohort_sizes = cohort_sizes, 
                                         min_cohorts = 3)
msSummary_COX <- combine_msviper_stouffer(cox_msviper_list, 
                                          cohort_sizes = cohort_sizes, 
                                          min_cohorts = 3)

msTOP_GS <- calculate_meta_score(msSummary_GS, msSummary_COX, 
                                 name1 = "GS", name2 = "Survival")
View(msTOP_GS)
View(msTOP_GS%>%filter(Is_Sig == TRUE))
View(msTOP_GS)

# 1. Extract top activated + top repressed genes 
top_act <- msTOP_GS %>% filter(Category == "Activated / Adverse")   %>% slice_head(n = 10) %>% pull(MR)
top_rep <- msTOP_GS %>% filter(Category == "Repressed / Favorable") %>% slice_head(n = 7) %>% pull(MR)

ordered_genes <- unique(c(top_act, top_rep, myGenes))
p3a
library(ggrepel)
# 2. Panel A: Quadrant plot with compact side-by-side bottom legends
p3a <- plot_mr_quadrant(
        meta_df         = msTOP_GS,
        name1           = "GS",
        name2           = "Survival",
        top_n_activated = 10,
        top_n_repressed = 7,
        highlight_genes = myGenes
) +
        guides(
                color = guide_legend(ncol = 1, order = 1, override.aes = list(size = 3.5, alpha = 1)),
                size  = guide_legend(ncol = 1, order = 2)
        ) +
        theme(
                legend.position   = "bottom",
                legend.box        = "horizontal",
                legend.box.just   = "top",
                legend.spacing.x  = unit(0.6, "cm"),
                legend.key.height = unit(0.4, "cm"),
                legend.title      = element_text(size = 9, face = "bold"),
                legend.text       = element_text(size = 8.5),
                axis.title.x = element_text(margin = margin(t = 5, b = ))
        )
p3a
# 3. Panel B: Two side-by-side dotplots with independent color/size scales
p3b_sub  <- make_single_dotplot(msSummary_GS,  ordered_genes, "TCGA-GS",  show_y = TRUE,  show_sig_sub = TRUE)
p3b_surv <- make_single_dotplot(msSummary_COX, ordered_genes, "Survival", show_y = FALSE, show_sig_sub = FALSE)
p3b_sub
p_fig3b_final
# 4. Combine everything cleanly
fig3 <- (p3a | (p3b_sub + p3b_surv)) +
        plot_layout(widths = c(1.1, 1.15)) +
        plot_annotation(tag_levels = list(c("A", "B", "")))

#---------------------- Fig 3B: Geneset-Enrichment der Regulons der Kandidaten -----
library(tidyverse)
library(msigdbr)

# 1. Extract regulon edges (positive and negative targets)
network_edges <- imap_dfr(regT, function(tf_data, tf_name) {
        tibble(
                source = tf_name,
                target = names(tf_data$tfmode),
                Mode   = tf_data$tfmode
        )
})

# 2. Curated gene sets: Core MSigDB Hallmarks + Gastric Epithelial C8 signatures
core_hallmarks <- c(
        "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
        "HALLMARK_MYOGENESIS",
        "HALLMARK_ANGIOGENESIS",
        "HALLMARK_TGF_BETA_SIGNALING",
        "HALLMARK_APICAL_JUNCTION",
        "HALLMARK_E2F_TARGETS",
        "HALLMARK_G2M_CHECKPOINT",
        "HALLMARK_MITOTIC_SPINDLE",
        "HALLMARK_MYC_TARGETS_V1"
)

gastric_c8 <- c(
        "BUSSLINGER_GASTRIC_MATURE_PIT_CELLS",
        "BUSSLINGER_GASTRIC_ISTHMUS_CELLS"
)

genesets_df <- bind_rows(
        msigdbr(species = "Homo sapiens", category = "H") %>% filter(gs_name %in% core_hallmarks),
        msigdbr(species = "Homo sapiens", category = "C8") %>% filter(gs_name %in% gastric_c8)
) %>%
        select(RawName = gs_name, gene = gene_symbol) %>%
        mutate(Pathway = RawName %>%
                       str_remove("^(HALLMARK|BUSSLINGER)_") %>%
                       str_replace_all("_", " ") %>%
                       str_to_title() %>%
                       str_replace("Epithelial Mesenchymal Transition", "EMT") %>%
                       str_replace("Tgf Beta", "TGF-β") %>%
                       str_replace("G2m", "G2/M") %>%
                       str_replace("E2f", "E2F") %>%
                       str_replace("Myc Targets V1", "MYC Targets"))

universe <- unique(network_edges$target)
pw_list  <- split(genesets_df$gene, genesets_df$Pathway)

# 3. Hypergeometric ORA for activated (Mode > 0) and repressed (Mode < 0) targets
ora_res <- map_dfr(ordered_genes, function(tf) {
        sub_edges <- network_edges %>% filter(source == tf)
        map_dfr(c("Activated", "Repressed"), function(dir) {
                targets <- if (dir == "Activated") {
                        sub_edges %>% filter(Mode > 0) %>% pull(target) %>% unique()
                } else {
                        sub_edges %>% filter(Mode < 0) %>% pull(target) %>% unique()
                }
                targets <- intersect(targets, universe)
                if (length(targets) < 5) return(NULL)
                
                map_dfr(names(pw_list), function(pw) {
                        pw_genes <- intersect(pw_list[[pw]], universe)
                        overlap  <- length(intersect(targets, pw_genes))
                        pval     <- phyper(overlap - 1, length(pw_genes),
                                           length(universe) - length(pw_genes),
                                           length(targets), lower.tail = FALSE)
                        tibble(MR = tf, Pathway = pw, Direction = dir, pval = pval)
                })
        })
}) %>%
        mutate(FDR = p.adjust(pval, method = "BH"))

# 4. Select dominant direction per MR-Pathway pair and set logical order
pw_order <- c(
        "EMT", "Myogenesis", "Angiogenesis", "TGF-β Signaling",
        "Apical Junction", "Gastric Mature Pit Cells", "Gastric Isthmus Cells",
        "E2F Targets", "G2/M Checkpoint", "Mitotic Spindle", "MYC Targets"
)

plot_df <- ora_res %>%
        group_by(MR, Pathway) %>%
        slice_min(order_by = pval, n = 1, with_ties = FALSE) %>%
        ungroup() %>%
        left_join(msTOP_GS %>% select(MR, Category), by = "MR") %>%
        mutate(
                Signed_Score = ifelse(Direction == "Activated", -log10(FDR), log10(FDR)),
                Signed_Score_capped = pmax(pmin(Signed_Score, 15), -15),
                Is_Sig = FDR < 0.05,
                MR = factor(MR, levels = rev(ordered_genes)),
                Pathway = factor(Pathway, levels = intersect(pw_order, unique(Pathway))),
                Category = factor(Category, levels = c("Activated / Adverse", "Repressed / Favorable"))
        )

# 5. Clean two-block dotplot
p_fig3b_final <- ggplot(plot_df, aes(x = Pathway, y = MR)) +
        geom_point(data = filter(plot_df, !Is_Sig),
                   size = 1.3, color = "grey82", shape = 16) +
        geom_point(data = filter(plot_df, Is_Sig),
                   aes(size = pmin(-log10(FDR), 15), fill = Signed_Score_capped),
                   shape = 21, color = "grey20", stroke = 0.5) +
        facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
        scale_fill_gradient2(
                low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                limits = c(-15, 15),
                name = "Regulon Enrichment\nSigned -log10(FDR)\n(+ Activated | - Repressed)"
        ) +
        scale_size_continuous(
                range = c(2.8, 6.8),
                limits = c(1.3, 15),
                breaks = c(2, 5, 10, 15),
                name = "-log10(FDR)"
        ) +
        theme_minimal(base_size = 11) +
        theme(
                panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.6),
                panel.grid.major = element_line(color = "grey93", linewidth = 0.35),
                strip.background = element_rect(fill = "grey92", color = "grey40", linewidth = 0.6),
                strip.text.y = element_text(face = "bold", size = 10, color = "black"),
                axis.text.x = element_text(angle = 38, hjust = 1, vjust = 1, color = "black", size = 9.5),
                axis.text.y = element_text(face = "italic", color = "black", size = 10),
                axis.title = element_blank(),
                panel.spacing.y = unit(0.4, "lines")
        )


# Variant fig3-1: including ORA of the regulon:---------------------------------
# 1. Kompakte Legende für Panel A (ohne "Concordance"-Titel)
p3a <- plot_mr_quadrant(
        meta_df         = msTOP_GS,
        name1           = "GS",
        name2           = "Survival",
        top_n_activated = 10,
        top_n_repressed = 7,
        highlight_genes = myGenes
) +
        guides(
                color = guide_legend(
                        title = NULL,
                        ncol = 1,
                        order = 1,
                        override.aes = list(size = 3.2, alpha = 1)
                ),
                size = guide_legend(
                        title.position = "top",
                        nrow = 1,
                        order = 2
                )
        ) +
        theme(
                legend.position   = "bottom",
                legend.box        = "horizontal",
                legend.box.just   = "center",
                legend.spacing.x  = unit(0.4, "cm"),
                legend.key.height = unit(0.35, "cm"),
                legend.title      = element_text(size = 8.5, face = "bold"),
                legend.text       = element_text(size = 8),
                legend.margin     = margin(t = 2, b = 0),
                axis.title.x      = element_text(margin = margin(t = 5, b = 0))
        )

# 2. Kompakte Legende für Panel B
p_fig3b_bottom <- p_fig3b_final +
        guides(
                fill = guide_colorbar(
                        barwidth = 5.5,
                        barheight = 0.5,
                        title.position = "top",
                        order = 1
                ),
                size = guide_legend(
                        title.position = "top",
                        nrow = 1,
                        keywidth = unit(0.25, "cm"),
                        order = 2
                )
        ) +
        theme(
                legend.position  = "bottom",
                legend.box       = "horizontal",
                legend.box.just  = "center",
                legend.spacing.x = unit(0.3, "cm"),
                legend.title     = element_text(size = 8, face = "bold"),
                legend.text      = element_text(size = 7.5),
                legend.margin    = margin(t = 2, r = 0, b = 0, l = 0)
        )

# 3. Zusammenfügen (tag_levels = "A" setzt automatisch "A" und "B")
fig3_1 <- (free(p3a, type = "space", side = "b") | plot_spacer() | p_fig3b_bottom) +
        plot_layout(widths = c(1.2, 0.04, 1.0)) +
        plot_annotation(tag_levels = "A") &
        theme(plot.tag = element_text(face = "bold", size = 14))

print(fig3_1)

paperPlots$fig3_1 <- fig3_1
#-------------------------------------------------------------------------------
saveRDS(paperPlots, FILES$paperPlots)


# 4 VIPER Analysis--------------------------------------------------------------
# 1. Compute single-sample VIPER activity per cohort (using cohort-specific regulons)

viper_list <- list(
        TCGA      = viper(dsetT, regT, verbose = FALSE),
        ACRG      = viper(dsetA, regA, verbose = FALSE),
        Yonsei    = viper(dsetY, regT, verbose = FALSE),
        Singapore = viper(dsetS, regT, verbose = FALSE)
)

# 2. Pool all 4 cohorts cleanly (z-scaled per gene & cohort to eliminate batch shifts)
combine_viper_list <- function(v_list, scale_per_cohort = FALSE) {
        common_genes <- Reduce(intersect, lapply(v_list, rownames))
        
        expr_list <- lapply(v_list, function(eset) {
                mat <- exprs(eset)[common_genes, , drop = FALSE]
                if (scale_per_cohort) mat <- t(scale(t(mat)))
                mat
        })
        pooled_exprs <- do.call(cbind, expr_list)
        
        pdata_list <- lapply(names(v_list), function(coh) {
                df <- pData(v_list[[coh]])
                df$Cohort <- coh
                df$Sample_ID <- rownames(df)
                df
        })
        pooled_pdata <- bind_rows(pdata_list)
        rownames(pooled_pdata) <- colnames(pooled_exprs)
        
        ExpressionSet(
                assayData = pooled_exprs,
                phenoData = AnnotatedDataFrame(pooled_pdata)
        )
}

viper_pooled_scaled <- combine_viper_list(viper_list, scale_per_cohort = TRUE)

#pca_a <- plot_cohort_pca(viper_pooled, var_name = "Cohort", 
#                title = "PCA - Pooled VIPER Activity")
pca_b <- plot_cohort_pca(viper_pooled_scaled, var_name = "Cohort", 
                         title = "PCA - Pooled VIPER Activity")
pca_c<- plot_cohort_pca(viper_pooled_scaled, var_name = "subtypeCGS", 
                        title = "PCA - Pooled VIPER Activity")

pca_a + pca_b + pca_c


#-------------- Fig 4: Validierung msVIPER auf Single-Sample-VIPER (Bulk + Zelllinien) ---
dsetCCLE  <- readRDS(FILES$CCLE)
viperCCLE <- viper(dsetCCLE, regT, method = "scale")
viperCCLE$tan_n
#-----------------------------------
library(ggplot2)
library(dplyr)

plot_gene_across_cohorts <- function(v_set,
                                     gene_name = "ZCCHC24",
                                     cohorts = c("TCGA", "ACRG", "Yonsei", "Singapore"),
                                     main_col = "subtypeTCGA",
                                     target_main = "GS",
                                     comp_col = "subtypeCGS",
                                     target_comp = "CGS1") {
        
        pd <- pData(v_set) %>%
                mutate(NES = as.numeric(exprs(v_set)[gene_name, ])) %>%
                filter(Cohort %in% cohorts)
        
        # Build 3 comparison groups per cohort: Non-GS (Others), TCGA-GS, and CGS1
        df_plot <- bind_rows(
                pd %>% filter(!is.na(.data[[main_col]]), .data[[main_col]] != target_main) %>% mutate(Group = "Others (non-GS)"),
                pd %>% filter(!is.na(.data[[main_col]]), .data[[main_col]] == target_main) %>% mutate(Group = target_main),
                pd %>% filter(!is.na(.data[[comp_col]]), .data[[comp_col]] == target_comp) %>% mutate(Group = target_comp)
        ) %>%
                mutate(
                        Cohort = factor(Cohort, levels = cohorts),
                        Group  = factor(Group, levels = c("Others (non-GS)", target_main, target_comp))
                )
        
        # Compute Cliff's delta per cohort (GS vs. Others and CGS1 vs. non-CGS1)
        calc_d <- function(x, y) {
                wt <- wilcox.test(x, y, exact = FALSE)
                2 * (as.numeric(wt$statistic) / (length(x) * length(y))) - 1
        }
        
        stats_df <- lapply(cohorts, function(coh) {
                sub <- pd %>% filter(Cohort == coh)
                d_gs  <- calc_d(sub$NES[sub[[main_col]] == target_main & !is.na(sub[[main_col]])],
                                sub$NES[sub[[main_col]] != target_main & !is.na(sub[[main_col]])])
                d_cgs <- calc_d(sub$NES[sub[[comp_col]] == target_comp & !is.na(sub[[comp_col]])],
                                sub$NES[sub[[comp_col]] != target_comp & !is.na(sub[[comp_col]])])
                data.frame(
                        Cohort = factor(coh, levels = cohorts),
                        label  = sprintf("GS: \u03b4=%.2f\nCGS1: \u03b4=%.2f", d_gs, d_cgs)
                )
        }) %>% bind_rows()
        
        ggplot(df_plot, aes(x = Group, y = NES, fill = Group)) +
                geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
                geom_violin(trim = FALSE, alpha = 0.8, color = "black", linewidth = 0.4, scale = "width") +
                geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, color = "black", linewidth = 0.45) +
                geom_text(data = stats_df, aes(x = 0.6, y = Inf, label = label),
                          inherit.aes = FALSE, hjust = 0, vjust = 1.25, size = 2.9, fontface = "bold", lineheight = 1.05) +
                facet_wrap(~ Cohort, nrow = 1) +
                scale_fill_manual(values = c("Others (non-GS)" = "#2B5C8F", "GS" = "#C0392B", "CGS1" = "#D97724")) +
                scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
                labs(
                        title = sprintf("%s Regulon Activity Across Independent Cohorts", gene_name),
                        x     = NULL,
                        y     = "VIPER Activity (NES)"
                ) +
                theme_classic(base_size = 11) +
                theme(
                        plot.title       = element_text(size = 11, face = "bold"),
                        axis.text.x      = element_text(angle = 30, hjust = 1, face = "bold", color = "black", size = 9),
                        strip.background = element_rect(fill = "grey95", color = "grey70"),
                        strip.text       = element_text(face = "bold", size = 10),
                        legend.position  = "none"
                )
}
#------------------Correlation plots VIPER vs. MRNA Expr------------------------
library(ggplot2)
library(dplyr)
library(patchwork)

plot_intra_subtype_cor <- function(expr_set,
                                   viper_set,
                                   gene_x = "ZEB1",
                                   gene_y = "GRHL2",
                                   subtype_col = "subtypeTCGA",
                                   subtype_val = "GS") {
        
        # Helper to extract & plot correlation for one modality (mRNA or VIPER)
        make_cor_panel <- function(eset, label_type, point_color) {
                pd <- Biobase::pData(eset)
                idx <- which(!is.na(pd[[subtype_col]]) & pd[[subtype_col]] == subtype_val)
                
                df <- data.frame(
                        x = as.numeric(Biobase::exprs(eset)[gene_x, idx]),
                        y = as.numeric(Biobase::exprs(eset)[gene_y, idx])
                ) %>% filter(!is.na(x), !is.na(y))
                
                ct <- cor.test(df$x, df$y, method = "pearson")
                p_txt <- ifelse(ct$p.value < 0.001, "p < 0.001", sprintf("p = %.3f", ct$p.value))
                stat_label <- sprintf("R = %.2f (%s)\nn = %d (%s)", ct$estimate, p_txt, nrow(df), subtype_val)
                
                ggplot(df, aes(x = x, y = y)) +
                        geom_point(color = point_color, alpha = 0.65, size = 2.0) +
                        geom_smooth(method = "lm", color = "black", fill = "grey80", linewidth = 0.8) +
                        annotate("text", x = Inf, y = Inf, label = stat_label,
                                 hjust = 1.08, vjust = 1.3, size = 3.2, fontface = "bold", color = "grey15") +
                        labs(
                                title = sprintf("%s Level", label_type),
                                x     = sprintf("%s (%s)", gene_x, label_type),
                                y     = sprintf("%s (%s)", gene_y, label_type)
                        ) +
                        theme_classic(base_size = 11) +
                        theme(
                                plot.title = element_text(size = 10.5, face = "bold", hjust = 0.5),
                                axis.title = element_text(size = 9.5, color = "black"),
                                axis.text  = element_text(size = 9, color = "black")
                        )
        }
        
        p_mrna  <- make_cor_panel(expr_set,  "mRNA Expression", "#5D6D7E")
        p_viper <- make_cor_panel(viper_set, "VIPER Activity",  "#C0392B")
        
        p_mrna + p_viper
}





genes_fig4 <- c("ZCCHC24", "ZEB1", "GRHL2", "FOXM1")

# Row 1 (Panel A): Pooled Bulk Cohorts (4 genes side by side)
row_bulk <- wrap_plots(
        lapply(genes_fig4, function(g) {
                plot_viper_violin(viper_pooled_scaled, g, "subtypeTCGA", c("GS", "CIN", "MSI", "EBV"), "subtypeCGS", "CGS1")
        }),
        ncol = 4
)

# Row 2 (Panel B): CCLE Gastric Cell Lines (4 genes side by side)
row_ccle <- wrap_plots(
        lapply(genes_fig4, function(g) {
                plot_viper_violin(viperCCLE, g, "tan_ntp_call", c("G-DIF", "G-INT"), "subtypeCGS", "CGS1")
        }),
        ncol = 4
)

# Row 3 (Panel C): Intra-GS Correlation (mRNA vs. VIPER)
viperTCGA_direct <- viper(dsetT, regT, method = "scale")
row_cor <- plot_intra_subtype_cor(dsetT, viper_list$TCGA, "ZCCHC24", "GRHL2", "subtypeTCGA", "GS")

row_cor2 <- plot_intra_subtype_cor(dsetT, viper_list$TCGA, "ZEB1", "GRHL2", "subtypeTCGA", "GS")
# Combine into complete Figure 4
fig4 <- (row_bulk / row_ccle / row_cor) +
        plot_annotation(tag_levels = list(c("A", "", "", "", "B", "", "", "", "C", "")))

fig4

row_bottom <- (row_cor | row_cor2)

fig4a <- (row_bulk / row_ccle / row_bottom) +
        plot_annotation(tag_levels = list(c("A", "", "", "", "B", "", "", "", "C", "", "D", "")))
fig4a
        
paperPlots$fig4 <- fig4
paperPlots$fig4a <- fig4a
saveRDS(paperPlots, FILES$paperPlots)



#--------------Fig 5. Gene specific survival------------------------------------
library(Biobase)
library(dplyr)
library(survminer)
library(patchwork)

# --- Panel A: ZCCHC24 KM plots (Median split calculated WITHIN each subgroup) ---
make_subgroup_km <- function(eset, sub_val = NULL, title_str) {
        eset_sub <- if (is.null(sub_val)) {
                eset
        } else {
                eset[, !is.na(eset$subtypeTCGA) & eset$subtypeTCGA == sub_val]
        }
        
        # Compute median split strictly within the filtered subgroup
        eset_sub <- add_risk_group(eset_sub, gene = "ZCCHC24", method = "median")
        
        plot_km(
                data   = pData(eset_sub),
                zeit   = "OS_months",
                status = "OS_Status",
                group  = "ZCCHC24_group",
                title  = title_str
        )
}

km_zcchc24_list <- list(
        Overall = make_subgroup_km(viper_pooled_scaled, NULL,  "ZCCHC24 – Overall"),
        CIN     = make_subgroup_km(viper_pooled_scaled, "CIN", "ZCCHC24 – CIN"),
        MSI     = make_subgroup_km(viper_pooled_scaled, "MSI", "ZCCHC24 – MSI"),
        GS      = make_subgroup_km(viper_pooled_scaled, "GS",  "ZCCHC24 – GS")
)

# --- Panel B: scan_genes_by_group (already splits within each subgroup) ---
genes_fig4 <- c("ZCCHC24", "ZEB1", "GRHL2", "FOXM1")

v_all <- viper_pooled_scaled
v_all$Overall <- "Overall"

cox_res <- bind_rows(
        scan_genes_by_group(list(Pooled = v_all),        genes_fig4, split_col = "Overall",     covariates = c("Age", "Sex", "AJCC")),
        scan_genes_by_group(list(Pooled = viper_pooled_scaled), genes_fig4, split_col = "subtypeTCGA", covariates = c("Age", "Sex", "AJCC"))
) %>%
        filter(Subgroup %in% c("Overall", "CIN", "MSI", "EBV", "GS")) %>%
        mutate(
                Gene     = factor(Gene, levels = rev(genes_fig4)),
                Subgroup = factor(Subgroup, levels = c("Overall", "CIN", "MSI", "EBV", "GS"))
        )

# Plot binary (within-subgroup median split) HRs to match Panel A 1:1
# (Note: if using your original plot_cox_dotplot without 'metric', temporarily map HR_cont = HR_bin, p_cont = p_bin)
cox_res_bin <- cox_res %>%
        mutate(HR_cont = HR_bin, p_cont = p_bin)

p5b <- plot_cox_dotplot(cox_res_bin, use_fdr = FALSE, title = "Multivariable Cox HR (Median Split)")

# Combine Panel A & Panel B
fig5 <- (wrap_plots(lapply(km_zcchc24_list, `[[`, "plot"), ncol = 2) | p5b) +
        plot_layout(widths = c(1.35, 1)) +
        plot_annotation(tag_levels = list(c("A", "", "", "", "B")))

fig5

make_subgroup_km(viper_pooled_scaled, "EBV",  "ZCCHC24 – EBV")

paperPlots$fig5 <- fig5
saveRDS(paperPlots, FILES$paperPlots)


#--------------Fig 6. Synergy Partners of ZCCHC24-------------------------------
# TODO: 'df_panel_b' (Ziel-Gene x Regulatoren mit tfmode, Program Epi/Mes, TCGA_Z)
#       wird in keinem gespeicherten Skript erzeugt -> Panel B aktuell nicht reproduzierbar.
ms_input  <- msGS$TCGA     # z. B. msGS$TCGA oder msGS$ACRG
reg_input <- regT          # passendes Regulon: regT oder regA
tan_file  <- FILES$tan2014

# ==============================================================================
# 1. Run Combinatorial & Synergy Analysis + Prepare Tan 2014 Signature
# ==============================================================================
# Test ZCCHC24 specifically against your candidate partner pool (runs in ~2 seconds!)
msTOP_GS

candidate_pool <- c(
        "ZCCHC24",
        "ZEB1", "BNC2", "TSHZ3", "ZFPM2", "RUNX1T1", "FOXP2",
        "GRHL2", "SMAD9", "PGR",
        "E2F2", "E2F7"
)

ms_comb <- msviperCombinatorial(ms_input, regulators = candidate_pool, verbose = FALSE)
ms_syn  <- msviperSynergy(ms_comb, per = 1000, verbose = FALSE)


# Load Tan 2014 epithelial/mesenchymal gene sets
tan_df <- read.delim(tan_file, stringsAsFactors = FALSE)
if ("Set" %in% colnames(tan_df)) tan_df <- subset(tan_df, Set == "Tumor")

epi_genes <- unique(tan_df[apply(tan_df, 1, function(r) any(grepl("Epi", r, ignore.case = TRUE))), 1])
mes_genes <- unique(tan_df[apply(tan_df, 1, function(r) any(grepl("Mes", r, ignore.case = TRUE))), 1])
tan_all   <- union(epi_genes, mes_genes)

sig_vec <- if (is.matrix(ms_input$signature)) ms_input$signature[, 1] else ms_input$signature

# ==============================================================================
# Panel A: Clean Partner Names + Wider X-Axis so NES Labels Never Clip
# ==============================================================================
syn_p <- ms_syn$es$synergy

syn_clustered_df <- data.frame(
        Pair      = names(syn_p),
        NES       = as.numeric(ms_syn$es$nes[names(syn_p)]),
        Size      = as.numeric(ms_syn$es$size[names(syn_p)]),
        Synergy_P = as.numeric(syn_p),
        FDR       = p.adjust(as.numeric(syn_p), method = "BH"),
        stringsAsFactors = FALSE
) %>%
        filter(grepl("ZCCHC24", Pair), grepl("^[^-]+--[^-]+$", Pair), FDR < 0.05) %>%
        mutate(
                # Keep only the partner name (since ZCCHC24 is already in the title)
                Partner     = gsub("ZCCHC24--|--ZCCHC24", "", Pair),
                negLog10FDR = -log10(pmax(FDR, 1e-12)),
                Module = case_when(
                        Partner %in% c("ZEB1", "BNC2", "TSHZ3", "ZFPM2", "RUNX1T1", "FOXP2") ~ "EMT / Mesenchymal",
                        Partner %in% c("E2F2", "E2F7")                                       ~ "Cell Cycle",
                        Partner %in% c("GRHL2", "SMAD9", "PGR")                              ~ "Epithelial / TGF-β",
                        TRUE                                                                 ~ "Other"
                ),
                Module = factor(Module, levels = c("EMT / Mesenchymal", "Epithelial / TGF-β", "Cell Cycle", "Other"))
        ) %>%
        arrange(Module, desc(negLog10FDR)) %>%
        mutate(Partner = factor(Partner, levels = rev(Partner)))

p6a <- ggplot(syn_clustered_df, aes(x = negLog10FDR, y = Partner, fill = Module)) +
        geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey45", linewidth = 0.5) +
        geom_col(width = 0.65, color = "black", linewidth = 0.4) +
        geom_text(aes(label = sprintf("NES=%.2f", NES)), hjust = -0.08, size = 2.8, color = "black") +
        facet_grid(Module ~ ., scales = "free_y", space = "free_y") +
        scale_fill_manual(
                values = c(
                        "EMT / Mesenchymal"  = "#C0392B",
                        "Epithelial / TGF-β" = "#2B5C8F",
                        "Cell Cycle"         = "#2E8B57",
                        "Other"              = "#7F8C8D"
                )
        ) +
        scale_x_continuous(expand = expansion(mult = c(0, 0.48))) +
        labs(
                title = "ZCCHC24 Synergy Partners",
                x     = expression(-log("Synergy FDR")),
                y     = NULL
        ) +
        theme_classic(base_size = 11) +
        theme(
                plot.title       = element_text(size = 11, face = "bold"),
                axis.text.y      = element_text(face = "bold.italic", color = "black", size = 9.5),
                axis.text.x      = element_text(color = "black", size = 9),
                strip.background = element_rect(fill = "grey95", color = "grey70"),
                strip.text.y     = element_text(angle = 0, face = "bold", size = 8.5, hjust = 0),
                panel.border     = element_rect(color = "grey80", fill = NA, linewidth = 0.4),
                panel.spacing.y  = unit(0.4, "lines"),
                legend.position  = "none"
        )

# ==============================================================================
# Panel B: Shared EMT Targets + Right-Side "GS Tumor (Z)" Outcome Column
# ==============================================================================
mrs_quad <- c("ZCCHC24", "ZEB1", "GRHL2", "E2F2")


# Extract regulator activity direction in GS tumor (+1 for ZCCHC24/ZEB1, -1 for GRHL2/E2F2)
reg_signs <- sign(ms_input$es$nes[mrs_quad])

df_b_left <- df_panel_b %>%
        pivot_longer(cols = all_of(mrs_quad), names_to = "Regulator", values_to = "tfmode") %>%
        mutate(
                reg_dir = reg_signs[Regulator],
                Mechanism = case_when(
                        is.na(tfmode)                 ~ "No direct edge",
                        reg_dir > 0 & tfmode > 0      ~ "Active induction (Target ↑)",
                        reg_dir < 0 & tfmode < 0      ~ "De-repression (Target ↑)",
                        reg_dir > 0 & tfmode < 0      ~ "Active repression (Target ↓)",
                        reg_dir < 0 & tfmode > 0      ~ "Loss of activation (Target ↓)"
                ),
                Mechanism = factor(Mechanism, levels = c(
                        "Active induction (Target ↑)",
                        "De-repression (Target ↑)",
                        "Active repression (Target ↓)",
                        "Loss of activation (Target ↓)",
                        "No direct edge"
                )),
                Regulator = factor(Regulator, levels = mrs_quad),
                Target    = factor(Target, levels = rev(df_panel_b$Target))
        )

p6b_left <- ggplot(df_b_left, aes(x = Regulator, y = Target, fill = Mechanism)) +
        geom_tile(color = "white", linewidth = 0.6) +
        facet_grid(Program ~ ., scales = "free_y", space = "free_y") +
        scale_fill_manual(
                values = c(
                        "Active induction (Target ↑)"   = "#B2182B",
                        "De-repression (Target ↑)"      = "#F4A582",
                        "Active repression (Target ↓)"  = "#2166AC",
                        "Loss of activation (Target ↓)" = "#92C5DE",
                        "No direct edge"                = "grey95"
                ),
                name = "Regulatory Mechanism"
        ) +
        labs(title = "Shared EMT Target Regulation", x = NULL, y = NULL) +
        theme_classic(base_size = 11) +
        theme(
                plot.title       = element_text(size = 11, face = "bold"),
                axis.text.x      = element_text(angle = 35, hjust = 1, face = "bold.italic", color = "black", size = 9.5),
                axis.text.y      = element_text(face = "italic", color = "black", size = 8.5),
                strip.background = element_blank(),
                strip.text.y     = element_blank(),
                axis.line        = element_blank(),
                legend.key.size  = unit(0.38, "cm"),
                legend.title     = element_text(size = 9, face = "bold"),
                legend.text      = element_text(size = 8.5)
        )


# Right part: Actual expression shift (Z-score) in TCGA-GS tumors
df_b_right <- df_panel_b %>%
        mutate(
                Col_Name = "GS Tumor",
                Target   = factor(Target, levels = rev(df_panel_b$Target))
        )

max_z <- max(abs(df_b_right$TCGA_Z), na.rm = TRUE)

p6b_right <- ggplot(df_b_right, aes(x = Col_Name, y = Target, fill = TCGA_Z)) +
        geom_tile(color = "white", linewidth = 0.5) +
        geom_text(aes(label = sprintf("%.1f", TCGA_Z)), size = 2.6, fontface = "bold", color = "black") +
        facet_grid(Program ~ ., scales = "free_y", space = "free_y") +
        scale_fill_gradient2(
                low      = "#2166AC",
                mid      = "white",
                high     = "#B2182B",
                midpoint = 0,
                limits   = c(-max_z, max_z),
                name     = "Tumor\nZ-score"
        ) +
        labs(title = " ", x = NULL, y = NULL) +
        theme_classic(base_size = 11) +
        theme(
                axis.text.x      = element_text(angle = 35, hjust = 1, face = "bold", color = "black", size = 9.5),
                axis.text.y      = element_blank(),
                axis.ticks.y     = element_blank(),
                strip.background = element_rect(fill = "grey95", color = "grey70"),
                strip.text.y     = element_text(angle = 0, face = "bold"),
                axis.line        = element_blank()
        )

# Combine Panel A + Panel B (left + right) cleanly
fig6_ab <- (p6a | (p6b_left + p6b_right + plot_layout(widths = c(4, 1.15), guides = "collect"))) +
        plot_layout(widths = c(1.15, 1.15)) +
        plot_annotation(tag_levels = list(c("A", "B", "")))

fig6_ab
paperPlots$fig6 <- fig6_ab
saveRDS(paperPlots, FILES$paperPlots)

#--------------Fig 7. Cross-Cancer: GS-Master-Regulatoren in TCGA-BRCA------------
BRCA_eset    <- readRDS(FILES$BRCA)
BRCA_tf      <- readRDS(FILES$regBRCA)
viperBRCA    <- viper(BRCA_eset, BRCA_tf, method = "scale")
msViper_BRCA <- readRDS(FILES$msviper_BRCA)   # aus 03

# ==============================================================================
# Panel A: Side-by-Side msVIPER Heatmap (Gastric GS vs. TCGA-BRCA Subtypes)
# ==============================================================================
top_act <- msTOP_GS %>% filter(Category == "Activated / Adverse")   %>% slice_head(n = 7) %>% pull(MR)
top_rep <- msTOP_GS %>% filter(Category == "Repressed / Favorable") %>% slice_head(n = 6) %>% pull(MR)


hormone_mrs  <- intersect(c("PGR", "AR", "GRHL2", "IRF6"), meta_GS$MR)
selected_mrs <- unique(c(top_act, hormone_mrs, top_rep))

ordered_mrs <- meta_GS %>%
        filter(MR %in% selected_mrs) %>%
        arrange(desc(Stouffer_NES)) %>%
        pull(MR)

df_gastric <- meta_GS %>%
        filter(MR %in% ordered_mrs) %>%
        transmute(
                MR      = factor(MR, levels = rev(ordered_mrs)),
                Subtype = "Gastric GS",
                NES     = Stouffer_NES,
                Sig     = ifelse(FDR_at_cutoff < 0.05, "*", "")
        )

brca_map <- c(
        "Breast Invasive Ductal Carcinoma_BRCA_LumA"   = "Ductal LumA",
        "Breast Invasive Lobular Carcinoma_BRCA_LumA"  = "Lobular LumA",
        "Breast Invasive Ductal Carcinoma_BRCA_LumB"   = "Ductal LumB",
        "Breast Invasive Ductal Carcinoma_BRCA_Her2"   = "Ductal Her2",
        "Breast Invasive Ductal Carcinoma_BRCA_Basal"  = "Ductal Basal"
)

df_brca <- lapply(names(brca_map), function(raw_name) {
        ms_obj <- msViper_BRCA[[raw_name]]
        if (is.null(ms_obj)) return(NULL)
        nes_vec <- ms_obj$es$nes[ordered_mrs]
        fdr_vec <- p.adjust(ms_obj$es$p.value, method = "BH")[ordered_mrs]
        data.frame(
                MR        = factor(ordered_mrs, levels = rev(ordered_mrs)),
                Subtype   = brca_map[[raw_name]],
                NES       = as.numeric(nes_vec),
                Sig       = ifelse(!is.na(fdr_vec) & as.numeric(fdr_vec) < 0.05, "*", ""),
                row.names = NULL,
                stringsAsFactors = FALSE
        )
}) %>%
        bind_rows() %>%
        mutate(Subtype = factor(Subtype, levels = unname(brca_map)))

max_g <- max(abs(df_gastric$NES), na.rm = TRUE)
p_brca_left <- ggplot(df_gastric, aes(x = Subtype, y = MR, fill = NES)) +
        geom_tile(color = "white", linewidth = 0.6) +
        geom_text(aes(label = sprintf("%.1f%s", NES, Sig)), size = 2.9, fontface = "bold") +
        scale_fill_gradient2(low = "#2B5C8F", mid = "white", high = "#C0392B", midpoint = 0,
                             limits = c(-max_g, max_g), name = "Gastric\nNES") +
        labs(title = "Gastric", x = NULL, y = NULL) +
        theme_classic(base_size = 11) +
        theme(
                plot.title  = element_text(size = 10.5, face = "bold", hjust = 0.5),
                axis.text.x = element_text(angle = 35, hjust = 1, face = "bold", color = "black", size = 9),
                axis.text.y = element_text(face = "bold.italic", color = "black", size = 9),
                axis.line   = element_blank()
        )

max_b <- max(abs(df_brca$NES), na.rm = TRUE)
p_brca_right <- ggplot(df_brca, aes(x = Subtype, y = MR, fill = NES)) +
        geom_tile(color = "white", linewidth = 0.6) +
        geom_text(aes(label = sprintf("%.1f%s", NES, Sig)), size = 2.8) +
        scale_fill_gradient2(low = "#2B5C8F", mid = "white", high = "#C0392B", midpoint = 0,
                             limits = c(-max_b, max_b), name = "BRCA\nNES") +
        labs(title = "TCGA-BRCA (* FDR < 0.05)", x = NULL, y = NULL) +
        theme_classic(base_size = 11) +
        theme(
                plot.title   = element_text(size = 10.5, face = "bold", hjust = 0.5),
                axis.text.x  = element_text(angle = 35, hjust = 1, face = "bold", color = "black", size = 9),
                axis.text.y  = element_blank(),
                axis.ticks.y = element_blank(),
                axis.line    = element_blank()
        )

panel_brca_heat <- (p_brca_left | p_brca_right) +
        plot_layout(widths = c(1.05, 4.3), guides = "collect")
panel_brca_heat
# ==============================================================================
# Panel B: Intra-Subtype Coupling (ZCCHC24 vs ZEB1) Colored by Mammary Stemness
# ==============================================================================
library(Biobase)
library(dplyr)
library(ggplot2)

plot_viper_cor <- function(eset,
                           gene_x = "ZEB1",
                           gene_y = "ZCCHC24",
                           subtype_col = "subtypePAM50",
                           subtypes = c("LumA", "Basal"),
                           color_col = NULL,
                           color_label = "Mammary\nStemness") {
        
        pd <- pData(eset)
        
        df <- data.frame(
                x       = as.numeric(exprs(eset)[gene_x, ]),
                y       = as.numeric(exprs(eset)[gene_y, ]),
                Subtype = as.character(pd[[subtype_col]]),
                col_val = if (!is.null(color_col)) pd[[color_col]] else NA_real_,
                stringsAsFactors = FALSE
        ) %>%
                filter(!is.na(x), !is.na(y), Subtype %in% subtypes) %>%
                mutate(Subtype = factor(Subtype, levels = subtypes))
        
        # Compute Pearson R and p-value per subtype
        stats_df <- df %>%
                group_by(Subtype) %>%
                summarise(
                        r = cor(x, y),
                        p = cor.test(x, y)$p.value,
                        n = n(),
                        .groups = "drop"
                ) %>%
                mutate(
                        p_txt = ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)),
                        label = sprintf("R = %.2f (%s)\nn = %d", r, p_txt, n)
                )
        
        p <- ggplot(df, aes(x = x, y = y))
        
        if (!is.null(color_col)) {
                p <- p +
                        geom_point(aes(color = col_val), alpha = 0.8, size = 2.0) +
                        scale_color_gradient2(low = "#2B5C8F", mid = "grey90", high = "#C0392B",
                                              midpoint = 0, name = color_label)
        } else {
                p <- p + geom_point(color = "#2B5C8F", alpha = 0.65, size = 2.0)
        }
        
        p +
                geom_smooth(method = "lm", color = "black", fill = "grey80", linewidth = 0.8) +
                geom_text(data = stats_df, aes(x = -Inf, y = Inf, label = label),
                          inherit.aes = FALSE, hjust = -0.06, vjust = 1.25, size = 3.0, fontface = "bold", lineheight = 1.1) +
                facet_wrap(~ Subtype, scales = "free") +
                labs(
                        title = sprintf("%s vs. %s Regulon Activity", gene_y, gene_x),
                        x     = sprintf("%s VIPER Activity (NES)", gene_x),
                        y     = sprintf("%s VIPER Activity (NES)", gene_y)
                ) +
                theme_classic(base_size = 11) +
                theme(
                        plot.title       = element_text(size = 11, face = "bold"),
                        strip.background = element_rect(fill = "grey95", color = "grey70"),
                        strip.text       = element_text(face = "bold", size = 10)
                )
}

#-------------------Stem Scores-------------------------------------------------

library(msigdbr)
library(dplyr)

# Fetch curated C2/C5 mammary & cancer stem cell signatures from MSigDB
msig_c2 <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CGP")

stem_sets <- msig_c2 %>%
        filter(gs_name %in% c(
                "LIM_MAMMARY_STEM_CELL_UP",
                "PECE_MAMMARY_STEM_CELL_UP",
                "BOQUEST_STEM_CELL_UP",
                "WONG_EMBRYONIC_STEM_CELL_CORE",
                "MALTA_CURATED_STEMNESS_MARKERS"
        )) %>%
        split(x = .$gene_symbol, f = .$gs_name)

# Compute z-scored single-sample signature score on BRCA_eset
expr_brca_z <- t(scale(t(Biobase::exprs(BRCA_eset))))

stem_scores_mat <- sapply(names(stem_sets), function(sig_name) {
        genes_use <- intersect(stem_sets[[sig_name]], rownames(expr_brca_z))
        colMeans(expr_brca_z[genes_use, , drop = FALSE], na.rm = TRUE)
})

# Check correlation with ZCCHC24 VIPER activity within Basal tumors
basal_idx <- which(pData(viperBRCA)$subtypePAM50 == "Basal" & pData(viperBRCA)$Histology == "IDC")
zc_basal  <- as.numeric(Biobase::exprs(viperBRCA)["ZCCHC24", basal_idx])


# Prepare IDC subset with Stemness score
viperBRCA_idc <- viperBRCA[, !is.na(viperBRCA$Histology) & viperBRCA$Histology == "IDC"]
pData(viperBRCA_idc)$Stem_Score <- stem_scores_mat[colnames(exprs(viperBRCA_idc)), "LIM_MAMMARY_STEM_CELL_UP"]

# 1. ZCCHC24 (Y) vs. ZEB1 (X)
p_zeb1 <- plot_viper_cor(viperBRCA_idc, gene_x = "ZEB1", color_col = "Stem_Score")

# 2. Easy swap to other partners (e.g., GRHL2, AR, PGR):
p_grhl2 <- plot_viper_cor(viperBRCA_idc, gene_x = "GRHL2", color_col = "Stem_Score")
p_pgr   <- plot_viper_cor(viperBRCA_idc, gene_x = "PGR",   color_col = "Stem_Score")

p_zeb1

fig_brca_final <- (wrap_elements(full = panel_brca_heat) | p_zeb1) +
        plot_layout(widths = c(1.15, 1.35)) +
        plot_annotation(tag_levels = "A")

fig_brca_final












paperPlots$fig7_BRCA <- fig_brca_final
saveRDS(paperPlots, FILES$paperPlots)


#--------------Supplement Fig. S1 / Table S1: ZCCHC24 Tumor-Subtypen vs. Normalgewebe-----
#   Tumor-Normal-Kohorten (aus scripts/053_Initiation_Analysis.R)
#   1) Tumoren -> GCclassifier (TCGA- und ACRG-System, Regeln wie in 01)
#      Shanxi (GSE29272, HG-U133A): 17 % (ACRG) bzw. 21 % (TCGA) der Classifier-Gene
#      fehlen auf dem Array (> 10 %-Grenze von classifyGC). Fehlende Gene werden wie in
#      classifyGC (impute.knn bei komplett fehlenden Zeilen) mit dem Proben-Mittelwert
#      aufgefüllt -> Subtypen für Shanxi mit Vorbehalt.
#   2) ZCCHC24: VIPER-Aktivität (TCGA-Regulon) und mRNA
#   3) Subtyp vs. Normal: Wilcoxon einseitig (Subtyp > Normal), BH-FDR;
#      Effekt: ΔNES (VIPER) bzw. log2FC (mRNA) = Mittelwert Subtyp − Mittelwert Normal
suppressPackageStartupMessages(library(GCclassifier))

init_files <- c(
        Shanxi     = "GSE29272_23052026_dset.rds",
        Yonsei2    = "GSE13861_10052026_dset.rds",
        KoreaG     = "GSE26899_10052026_dset.rds",
        Ruijin     = "GSE54129_09052026_dset.rds",
        Singapore2 = "GSE29998_17042026_dset.rds")
init_geo <- c(Shanxi = "GSE29272", Yonsei2 = "GSE13861", KoreaG = "GSE26899",
              Ruijin = "GSE54129", Singapore2 = "GSE29998")

# Fehlende Classifier-Gene mit Proben-Mittelwert auffüllen (entspricht impute.knn für leere Zeilen)
gc_required <- unique(unlist(lapply(c("gc.acrg.emt", "gc.tcga"), function(m)
        get(m, envir = asNamespace("GCclassifier"))$required.gene)))
fill_missing_genes <- function(x) {
        miss <- setdiff(gc_required, rownames(x))
        if (!length(miss)) return(x)
        rbind(x, matrix(colMeans(x, na.rm = TRUE), nrow = length(miss), ncol = ncol(x),
                        byrow = TRUE, dimnames = list(miss, colnames(x))))
}

gc_recode_acrg <- function(x) dplyr::recode(as.character(x), "MSS/EMT" = "EMT",
                                            "MSS/TP53+" = "MSS/TP53pos", "MSS/TP53-" = "MSS/TP53neg")

prep_init <- function(file) {
        d  <- readRDS(file.path(PATHS$raw, "initiation", file))
        st <- tolower(as.character(d$sample_type))
        st[st == "gc"] <- "tumor"
        keep <- st %in% c("tumor", "normal")                  # GIST ausschließen
        d  <- d[, keep]
        d$sample_type <- st[keep]
        rownames(d)[rownames(d) == "C10orf56"] <- "ZCCHC24"   # altes Gensymbol
        x <- exprs(d[, d$sample_type == "tumor"]); x[x < 0] <- 0
        imputed <- mean(!gc_required %in% rownames(x))
        if (imputed > 0.10) x <- fill_missing_genes(x)   # nur oberhalb der 10-%-Grenze (Shanxi)
        resA <- classifyGC(x, method = "ACRG", idType = "SYMBOL", verbose = FALSE)
        resT <- classifyGC(x, method = "TCGA", idType = "SYMBOL", verbose = FALSE)
        tcga_cols <- c("CIN", "EBV", "GS", "MSI")
        P <- sapply(tcga_cols, function(k) as.numeric(sub("^<\\s*", "", resT[[k]])))
        d$subtypeTCGA <- d$subtypeACRG <- NA_character_
        d$subtypeACRG[d$sample_type == "tumor"] <- gc_recode_acrg(resA$subtype)
        d$subtypeTCGA[d$sample_type == "tumor"] <- tcga_cols[max.col(P, ties.method = "first")]
        d$GroupTCGA <- ifelse(d$sample_type == "normal", "Normal", d$subtypeTCGA)
        d$GroupACRG <- ifelse(d$sample_type == "normal", "Normal", d$subtypeACRG)
        message(sprintf("  %-28s Tumor %3d, Normal %3d, fehlende Classifier-Gene %.0f%%",
                        file, sum(d$sample_type == "tumor"), sum(d$sample_type == "normal"), 100 * imputed))
        d
}
init_list  <- lapply(init_files, prep_init)
viper_init <- lapply(init_list, function(d) viper(d, regT, method = "scale", verbose = FALSE))

# Subtyp vs. Normal: Mittelwertdifferenz + Wilcoxon einseitig
test_vs_normal <- function(values, group, levels) {
        bind_rows(lapply(setdiff(levels, "Normal"), function(lv) {
                x <- values[group %in% lv];       x <- x[!is.na(x)]
                y <- values[group %in% "Normal"]; y <- y[!is.na(y)]
                if (length(x) < 3 || length(y) < 3) return(NULL)
                data.frame(Group = lv, n = length(x), n_normal = length(y),
                           Delta = mean(x) - mean(y),
                           p     = wilcox.test(x, y, alternative = "greater", exact = FALSE)$p.value)
        }))
}

lv_tcga <- c("Normal", "GS", "CIN", "MSI", "EBV")
lv_acrg <- c("Normal", "EMT", "MSS/TP53neg", "MSS/TP53pos", "MSI")

zc_results <- bind_rows(lapply(names(init_list), function(coh) {
        d <- init_list[[coh]]; v <- viper_init[[coh]]
        out <- list(
                test_vs_normal(exprs(v)["ZCCHC24", ], d$GroupTCGA, lv_tcga) %>% mutate(System = "TCGA", Level = "VIPER"),
                test_vs_normal(exprs(v)["ZCCHC24", ], d$GroupACRG, lv_acrg) %>% mutate(System = "ACRG", Level = "VIPER"))
        if ("ZCCHC24" %in% rownames(d)) out <- c(out, list(
                test_vs_normal(exprs(d)["ZCCHC24", ], d$GroupTCGA, lv_tcga) %>% mutate(System = "TCGA", Level = "mRNA"),
                test_vs_normal(exprs(d)["ZCCHC24", ], d$GroupACRG, lv_acrg) %>% mutate(System = "ACRG", Level = "mRNA")))
        bind_rows(out) %>% mutate(Cohort = coh, GEO = init_geo[[coh]])
})) %>%
        group_by(Level, System) %>%
        mutate(FDR = p.adjust(p, "BH")) %>%
        ungroup() %>%
        mutate(Effect = ifelse(Level == "VIPER", "delta_NES", "log2FC")) %>%
        select(Cohort, GEO, Level, System, Group, n, n_normal, Effect, Delta, p, FDR)

# Boxplot: Normal als Referenz, Sterne = FDR (Subtyp > Normal)
plot_vs_normal <- function(values_list, group_list, levels, res, level, system,
                           ylab = "VIPER Activity (NES)", gene = "ZCCHC24") {
        cohorts <- names(values_list)
        labs_x  <- setNames(sprintf("%s (%s)", cohorts, init_geo[cohorts]), cohorts)
        df <- bind_rows(lapply(cohorts, function(coh) data.frame(
                Cohort = coh, Value = as.numeric(values_list[[coh]]), Group = group_list[[coh]]))) %>%
                filter(Group %in% levels) %>%
                mutate(Group = factor(Group, levels = levels), Cohort = factor(labs_x[Cohort], levels = labs_x))
        lab <- res %>%
                filter(Level == level, System == system, Cohort %in% cohorts) %>%
                mutate(stars  = case_when(FDR < 0.001 ~ "***", FDR < 0.01 ~ "**", FDR < 0.05 ~ "*", TRUE ~ "ns"),
                       Group  = factor(Group, levels = levels),
                       Cohort = factor(labs_x[Cohort], levels = labs_x))
        cols <- setNames(c("grey75", "#C0392B", "#2B5C8F", "#2E8B57", "#7D3C98"), levels)
        ggplot(df, aes(Group, Value, fill = Group)) +
                geom_boxplot(width = 0.65, outlier.shape = NA, color = "black", linewidth = 0.4, alpha = 0.85) +
                geom_jitter(width = 0.15, size = 0.6, alpha = 0.45, color = "grey20") +
                geom_text(data = lab, aes(x = Group, y = Inf, label = stars),
                          vjust = 1.3, size = 3.2, inherit.aes = FALSE) +
                facet_wrap(~ Cohort, nrow = 1, scales = "free_y") +
                scale_fill_manual(values = cols) +
                scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
                labs(title    = sprintf("%s: %s subtypes vs. normal gastric mucosa (%s)", gene, system, level),
                     subtitle = "One-sided Wilcoxon test (subtype > normal), BH-FDR: * <0.05, ** <0.01, *** <0.001",
                     x = NULL, y = ylab) +
                theme_classic(base_size = 10) +
                theme(plot.title       = element_text(face = "bold"),
                      legend.position  = "none",
                      axis.text.x      = element_text(angle = 35, hjust = 1, face = "bold", color = "black"),
                      strip.background = element_rect(fill = "grey95", color = "grey70"),
                      strip.text       = element_text(face = "bold", size = 8.5))
}

vip_zc   <- lapply(viper_init, function(v) exprs(v)["ZCCHC24", ])
grp_T    <- lapply(init_list, `[[`, "GroupTCGA")
grp_A    <- lapply(init_list, `[[`, "GroupACRG")
has_mrna <- names(init_list)[sapply(init_list, function(d) "ZCCHC24" %in% rownames(d))]
mrna_zc  <- lapply(init_list[has_mrna], function(d) exprs(d)["ZCCHC24", ])

p_zc_viper_T <- plot_vs_normal(vip_zc, grp_T, lv_tcga, zc_results, "VIPER", "TCGA")
p_zc_viper_A <- plot_vs_normal(vip_zc, grp_A, lv_acrg, zc_results, "VIPER", "ACRG")
p_zc_mrna_T  <- plot_vs_normal(mrna_zc, grp_T[has_mrna], lv_tcga, zc_results, "mRNA", "TCGA",
                               ylab = "mRNA expression (log2)")
fig_zc_normal <- p_zc_viper_T / p_zc_viper_A / p_zc_mrna_T

paperPlots$figS1_ZCCHC24_normal <- fig_zc_normal
write.csv(zc_results, file.path(PATHS$output, "TableS1_ZCCHC24_tumor_vs_normal.csv"), row.names = FALSE)
saveRDS(paperPlots, FILES$paperPlots)
