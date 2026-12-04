# ==============================================================================
# 05_Fig7_BRCA.R
# Fig 7: Cross-Cancer-Vergleich TCGA-BRCA. Input: data/other_cohorts/BRCA, results/msViperResults. Output: paperPlots$fig7_BRCA
# ==============================================================================
source("paper/00_Setup.R")
source("paper/02_Functions_Paper.R")

# 1. Read the BRCA clinical metadata file

library(Biobase)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

BRCA_eset <- BRCA_eset <- readRDS("data/other_cohorts/BRCA/BRCA_eset_clean2.rds")
BRCA_tf <- readRDS("data/other_cohorts/BRCA/TF_network.rds") 
viper_brca <- viper(BRCA_eset, BRCA_tf, method = "scale")
msViper_BRCA <- readRDS("results/msViperResults/msVIPER_BRCA.rds")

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











