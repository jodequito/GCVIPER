

# Define matching lists of datasets and regulons
dset_list_Test <- list(
        TCGA      = dsetT,
        ACRG      = dsetA,
        Yonsei    = dsetY,
        Singapore = dsetS
)

regulon_list <- list(
        TCGA      = regT,
        ACRG      = regA,
        Yonsei    = regA,
        Singapore = regT)

# Run target subtype (e.g., "EMT" in ACRG classification or "CGS1" in CGS) across all 4 cohorts in parallel
msVIPER_GS <- run_msviper_cohorts_parallel(
        eset_list      = dset_list_Test,
        regulon_list   = regulon_list,
        subtype_col    = "subtypeTCGA",
        target_subtype = "GS",
        per            = 1000
)

cohort_sizes
meta_GS <- combine_msviper_stouffer(msVIPER_GS, cohort_sizes, min_cohorts = 3)
meta_COX_GS <- calculate_meta_score(meta_GS, msSummary_COX, name1 = "GS")
plot_mr_quadrant(meta_COX_GS, name1 = "GS", 
                 top_n_activated = 10, top_n_repressed = 10, highlight_genes = NULL)

msSummary
dsetTcheck    <- readRDS("data/TCGA/TCGA_DSET_CLEAN.rds")
dsetTcheckGAC <- dsetTcheck[, dsetTcheck$LAUREN != "EAC"]
a <- data.frame(
        check = dsetTcheck$subtypeTCGA,
        original = dsetTall$subtypeTCGA
)

#-------------------------------------------------------------------------------
# Validation of the msVIPER results on single sample VIPER bulk and cells
library(Biobase)
library(dplyr)
library(viper)

dsetCCLE <- readRDS("data/cells/dsetCCLC_CGS_classified.rds")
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

# Run for ZCCHC24 across all 4 cohorts
plot_gene_across_cohorts(viper_pooled_scaled, gene_name = "ZCCHC24")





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




#----------------------Fig 3 B ------- Geneset-Enrichment of regulons of Candidates---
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

print(p_fig3b_final)


View(msigdbr(species = "Homo sapiens", category = "C8") %>%
        filter(str_detect(gs_name, "GASTRIC|STOMACH")) %>%
        count(gs_name, name = "n_genes"))





