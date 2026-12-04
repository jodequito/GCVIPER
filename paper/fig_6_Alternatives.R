library(msigdbr)

# ==============================================================================
# 2. Extract ZCCHC24 & ZEB1 Shared Co-Regulon + GS Signature Z-Scores
# ==============================================================================
reg_zc <- data.frame(
        Gene    = names(reg_input[["ZCCHC24"]]$tfmode),
        Mode_ZC = as.numeric(reg_input[["ZCCHC24"]]$tfmode),
        stringsAsFactors = FALSE
)

reg_zeb <- data.frame(
        Gene     = names(reg_input[["ZEB1"]]$tfmode),
        Mode_ZEB = as.numeric(reg_input[["ZEB1"]]$tfmode),
        stringsAsFactors = FALSE
)

# Schnittmenge (Co-Regulon) mit konsistenter Regulationsrichtung
coreg_df <- inner_join(reg_zc, reg_zeb, by = "Gene") %>%
        filter(sign(Mode_ZC) == sign(Mode_ZEB)) %>%
        mutate(
                GS_Z = as.numeric(sig_vec[Gene]),
                Tan_Status = case_when(
                        Gene %in% mes_genes ~ "Tan Mesenchymal",
                        Gene %in% epi_genes ~ "Tan Epithelial",
                        TRUE                ~ "Other Target"
                ),
                Tan_Status = factor(Tan_Status, levels = c("Tan Mesenchymal", "Tan Epithelial", "Other Target"))
        ) %>%
        filter(!is.na(GS_Z))

# Top 12 aktivierte & Top 12 reprimierte Co-Regulon-Gene in der GS-Signatur auswählen
top_co_genes <- bind_rows(
        coreg_df %>% filter(Mode_ZC > 0) %>% arrange(desc(GS_Z)) %>% slice_head(n = 12),
        coreg_df %>% filter(Mode_ZC < 0) %>% arrange(GS_Z)       %>% slice_head(n = 12)
) %>%
        arrange(GS_Z) %>%
        mutate(Gene = factor(Gene, levels = unique(Gene)))

# Plot B1: Direkte Co-Regulon-Zielgene in der GS-Signatur (Z-Werte)
p6b_genes <- ggplot(top_co_genes, aes(x = GS_Z, y = Gene, fill = Tan_Status)) +
        geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
        geom_col(width = 0.7, color = "grey25", linewidth = 0.3) +
        scale_fill_manual(
                values = c(
                        "Tan Mesenchymal" = "#C0392B",
                        "Tan Epithelial"  = "#2B5C8F",
                        "Other Target"    = "grey75"
                ),
                name = "Tan 2014 Signature"
        ) +
        labs(
                title = "Shared ZCCHC24–ZEB1 Co-Regulon Targets",
                x     = "GS Signature Z-Score (GS vs. Others)",
                y     = NULL
        ) +
        theme_classic(base_size = 11) +
        theme(
                plot.title      = element_text(size = 11, face = "bold"),
                axis.text.y     = element_text(face = "italic", color = "black", size = 8.5),
                axis.text.x     = element_text(color = "black", size = 9),
                legend.position = "bottom",
                legend.title    = element_text(size = 8.5, face = "bold"),
                legend.text     = element_text(size = 8)
        )

p6b_genes
# ==============================================================================
# 3. ORA: Potenzierung im Co-Regulon vs. Einzel-Regulons (Tan + Hallmarks)
# ==============================================================================
universe <- unique(unlist(lapply(reg_input, function(x) names(x$tfmode))))

# Kompakte Test-Signaturen: Tan 2014 + Kernsignalwege aus Hallmarks
h_sub <- msigdbr(species = "Homo sapiens", category = "H") %>%
        filter(gs_name %in% c(
                "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                "HALLMARK_TGF_BETA_SIGNALING",
                "HALLMARK_ANGIOGENESIS",
                "HALLMARK_APICAL_JUNCTION",
                "HALLMARK_MYOGENESIS"
        )) %>%
        mutate(Set = gs_name %>%
                       str_remove("^HALLMARK_") %>%
                       str_replace_all("_", " ") %>%
                       str_to_title() %>%
                       str_replace("Epithelial Mesenchymal Transition", "Hallmark EMT") %>%
                       str_replace("Tgf Beta", "TGF-β")) %>%
        select(Set, Gene = gene_symbol)

eval_sets <- bind_rows(
        tibble(Set = "Tan Mesenchymal (Up)", Gene = mes_genes),
        tibble(Set = "Tan Epithelial (Down)", Gene = epi_genes),
        h_sub
)
eval_list <- split(eval_sets$Gene, eval_sets$Set)

# Drei Gruppen vergleichen: ZCCHC24 allein, ZEB1 allein, Co-Regulon (beide)
regulon_groups <- list(
        "ZCCHC24 only"      = setdiff(reg_zc$Gene, reg_zeb$Gene),
        "ZEB1 only"         = setdiff(reg_zeb$Gene, reg_zc$Gene),
        "Shared Co-Regulon" = coreg_df$Gene
)

ora_coreg <- map_dfr(names(regulon_groups), function(grp) {
        t_genes <- intersect(regulon_groups[[grp]], universe)
        map_dfr(names(eval_list), function(sname) {
                s_genes  <- intersect(eval_list[[sname]], universe)
                overlap  <- length(intersect(t_genes, s_genes))
                pval     <- phyper(overlap - 1, length(s_genes),
                                   length(universe) - length(s_genes),
                                   length(t_genes), lower.tail = FALSE)
                expected <- (length(t_genes) * length(s_genes)) / length(universe)
                fe       <- ifelse(expected > 0, overlap / expected, 0)
                tibble(Group = grp, Signature = sname, Overlap = overlap, FoldEnrichment = fe, pval = pval)
        })
}) %>%
        mutate(
                FDR = p.adjust(pval, method = "BH"),
                negLog10FDR = -log10(pmax(FDR, 1e-20)),
                Group = factor(Group, levels = c("ZCCHC24 only", "ZEB1 only", "Shared Co-Regulon")),
                Signature = factor(Signature, levels = rev(c(
                        "Tan Mesenchymal (Up)", "Hallmark EMT", "Angiogenesis", "TGF-β Signaling",
                        "Tan Epithelial (Down)", "Apical Junction"
                )))
        )

# Plot B2: ORA-Vergleich (zeigt die höhere Wirkmächtigkeit des Co-Regulons!)
p6b_ora <- ggplot(ora_coreg, aes(x = Group, y = Signature)) +
        geom_point(aes(size = pmin(negLog10FDR, 15), fill = FoldEnrichment),
                   shape = 21, color = "grey20", stroke = 0.5) +
        geom_text(data = filter(ora_coreg, FDR < 0.05), label = "*", size = 3.8, vjust = 0.78) +
        scale_fill_gradient(low = "#FDE0DD", high = "#99000D", name = "Fold\nEnrichment") +
        scale_size_continuous(range = c(2, 7), name = "-log10(FDR)") +
        labs(
                title = "EMT Potentiation (ORA)",
                x     = NULL,
                y     = NULL
        ) +
        theme_classic(base_size = 11) +
        theme(
                plot.title      = element_text(size = 11, face = "bold"),
                axis.text.x     = element_text(angle = 35, hjust = 1, color = "black", size = 9, face = "bold"),
                axis.text.y     = element_text(color = "black", size = 9),
                panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
                legend.position = "right",
                legend.title    = element_text(size = 8.5, face = "bold"),
                legend.text     = element_text(size = 8)
        )
p6b_ora

# ==============================================================================
# 4. Combine into Publication-Ready Figure (A: Synergy | B: Co-Regulon | C: ORA)
# ==============================================================================
fig_synergy_emt <- (p6a | p6b_genes | p6b_ora) +
        plot_layout(widths = c(1.0, 1.15, 0.85)) +
        plot_annotation(tag_levels = "A") &
        theme(plot.tag = element_text(face = "bold", size = 14))

print(fig_synergy_emt)
