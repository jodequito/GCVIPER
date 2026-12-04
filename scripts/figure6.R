#-------------------------------------------------------------------------------
library(viper)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# ==============================================================================
# 0. Define Flexible Inputs (Swap easily to test other cohorts/regulons)
# ==============================================================================
ms_input  <- msGS$TCGA     # e.g., msGS$TCGA or msGS$ACRG
reg_input <- regT          # matching regulon: regT or regA
tan_file  <- "data/signatures/Tan_2014_Epi_Mes.txt"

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
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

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

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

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

# Combine Panel A + Panel B (left mechanism matrix + right GS Tumor Z-score)
fig6_ab <- (p6a | (p6b_left + p6b_right + plot_layout(widths = c(4, 1.15), guides = "collect"))) +
        plot_layout(widths = c(1.1, 1.25)) +
        plot_annotation(tag_levels = list(c("A", "B", "")))

fig6_ab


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


