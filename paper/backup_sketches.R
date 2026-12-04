# functions drafts for paper----------------------------------------------------
# Boxplots 
library(ggplot2)
library(ggpubr)

plot_viper_box <- function(v_set,
                           gene_name,
                           group_col = "subtypeCGS",
                           group_levels = paste0("CGS", 1:6),
                           ref_col = NULL,
                           ref_val = NULL,
                           show_pval = TRUE,
                           title = NULL) {
        
        if (!gene_name %in% rownames(exprs(v_set))) {
                stop(paste("Gene", gene_name, "not found in VIPER matrix!"))
        }
        
        pd <- pData(v_set) %>%
                mutate(NES = as.numeric(exprs(v_set)[gene_name, ]))
        
        # Combine main classification groups with optional reference bar (e.g., TCGA-GS or CCLE G-DIF)
        df_main <- pd %>%
                filter(!is.na(.data[[group_col]])) %>%
                mutate(Plot_Group = as.character(.data[[group_col]]))
        
        if (!is.null(ref_col) && !is.null(ref_val)) {
                df_ref <- pd %>%
                        filter(!is.na(.data[[ref_col]]), .data[[ref_col]] == ref_val) %>%
                        mutate(Plot_Group = ref_val)
                plot_df <- bind_rows(df_ref, df_main)
                all_levels <- c(ref_val, group_levels)
        } else {
                plot_df <- df_main
                all_levels <- group_levels
        }
        
        plot_df <- plot_df %>%
                filter(Plot_Group %in% all_levels) %>%
                mutate(Plot_Group = factor(Plot_Group, levels = all_levels))
        
        # Nature/NPG-inspired palette matching your KM plots
        npg_colors <- c("#C0392B", "#2B5C8F", "#2E8B57", "#7D3C98", "#D97724", "#17A589", "#5D6D7E")
        
        p <- ggplot(plot_df, aes(x = Plot_Group, y = NES, fill = Plot_Group)) +
                geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
                geom_boxplot(outlier.shape = NA, width = 0.62, alpha = 0.85, color = "black", linewidth = 0.45) +
                geom_jitter(width = 0.18, alpha = 0.22, size = 0.9, color = "grey20") +
                scale_fill_manual(values = npg_colors[seq_along(all_levels)]) +
                labs(
                        title = ifelse(is.null(title), paste0(gene_name, " Activity"), title),
                        x     = NULL,
                        y     = "VIPER Activity (NES)"
                ) +
                theme_classic(base_size = 11) +
                theme(
                        plot.title      = element_text(size = 11, face = "bold", hjust = 0),
                        axis.text.x     = element_text(angle = 30, hjust = 1, face = "bold", color = "black", size = 9.5),
                        axis.text.y     = element_text(color = "black", size = 9.5),
                        axis.title.y    = element_text(size = 10, color = "black"),
                        legend.position = "none"
                )
        
        # Add global Kruskal-Wallis p-value across the CGS groups
        if (show_pval) {
                p <- p + stat_compare_means(
                        data        = df_main %>% mutate(Plot_Group = factor(Plot_Group, levels = group_levels)),
                        method      = "kruskal.test",
                        label       = "p.format",
                        label.x.npc = "left",
                        label.y.npc = "top",
                        size        = 3.2
                )
        }
        
        return(p)
}
library(patchwork)

myGenes <- c("ZCCHC24", "GRHL2", "ZEB1", "IRF6", "BNC2", "HNF1A")

# 1. Pooled Patient Cohorts (Bild 1): GS vs. CGS1-6
plots_bulk <- lapply(myGenes, function(g) {
        plot_viper_box(
                v_set        = viper_pooled_scaled,
                gene_name    = g,
                group_col    = "subtypeCGS",
                group_levels = paste0("CGS", 1:6),
                ref_col      = "subtypeTCGA",
                ref_val      = "GS"
        )
})
wrap_plots(plots_bulk, ncol = 2)

# 2. Cell Lines / CCLE (Bild 4): G-DIF vs. CGS1-6
plots_ccle <- lapply(myGenes, function(g) {
        plot_viper_box(
                v_set        = viperCCLE,
                gene_name    = g,
                group_col    = "subtypeCGS",
                group_levels = paste0("CGS", 1:6),
                ref_col      = "subtypeTan", # adjust column name of G-DIF in viperCCLE if needed
                ref_val      = "G-DIF"
        )
})
wrap_plots(plots_ccle, ncol = 2)
