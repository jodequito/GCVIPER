# ==============================================================================
# 05_Drafts.R
# Spielwiese: Exploration, neue Plots, Varianten. Kein Teil der Pipeline.
# Was hier fertig wird, wandert in 04_Figures_Tables_Paper.R (bzw. 02 für Funktionen).
# ==============================================================================
source("paper/00_Setup.R")
source("paper/02_Functions_Paper.R")
suppressPackageStartupMessages({
        library(viper)
        library(ggplot2)
        library(patchwork)
})

# ---- Standard-Inputs (bei Bedarf auskommentieren) ----------------------------
dsetTall <- readRDS(FILES$TCGA)
dsetT    <- dsetTall[, dsetTall$Lauren != "eac"]
dsetA    <- readRDS(FILES$ACRG)
dsetY    <- readRDS(FILES$Yonsei)
dsetS    <- readRDS(FILES$Singapore)
regT     <- readRDS(FILES$regT)
regA     <- readRDS(FILES$regA)
paperPlots <- readRDS(FILES$paperPlots)

cohort_sizes <- c(TCGA = 420, ACRG = 300, Yonsei = 357, Singapore = 192)
myGenes      <- c("ZCCHC24", "ZEB1", "BNC2", "GRHL2", "IRF6", "HNF1A")

# ---- Entwürfe ----------------------------------------------------------------

# Aus 03 verschoben (benötigt meta_GS / meta_Cox bzw. msTOP_GS aus 04, Kapitel 3):
# meta_combined <- calculate_meta_score(meta_GS, meta_Cox, name1 = "GS", name2 = "Survival")
# plot_mr_quadrant(meta_df = msTOP_GS, name1 = "GS", name2 = "Survival",
#                  top_n_activated = 5, top_n_repressed = 5, highlight_genes = myGenes)

# Aus darft.R (Abgleich alte vs. neue TCGA-Subtypen; erledigt durch tests/compare_exprData.R)

# ==============================================================================
# DRAFT: ZCCHC24 Tumor (nach Subtyp) vs. Normalgewebe
#   Datensätze aus scripts/053_Initiation_Analysis.R (Tumor + Normal)
#   1) Tumoren -> GCclassifier (TCGA- und ACRG-System, wie in 01)
#   2) VIPER-Aktivität (TCGA-Regulon) und mRNA von ZCCHC24
#   3) Test je Subtyp vs. Normal: Wilcoxon einseitig (Subtyp > Normal), BH, Cliff's delta
# ==============================================================================
suppressPackageStartupMessages(library(GCclassifier))

# Hilfsfunktionen aus 01 übernehmen (recode_acrg, classify_gc)
local({
        ex <- parse("paper/01_Data_Engineering.R")
        keep <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                               is.name(e[[2]]) && as.character(e[[2]]) %in% c("recode_acrg", "classify_gc"), ex)
        for (e in keep) eval(e, envir = globalenv())
})

init_files <- c(
        Shanxi     = "GSE29272_23052026_dset.rds",
        Yonsei2    = "GSE13861_10052026_dset.rds",
        KoreaG     = "GSE26899_10052026_dset.rds",
        Ruijin     = "GSE54129_09052026_dset.rds",
        Singapore2 = "GSE29998_17042026_dset.rds")

prep_init <- function(file) {
        d  <- readRDS(file.path(PATHS$raw, "initiation", file))
        st <- tolower(as.character(d$sample_type))
        st[st == "gc"] <- "tumor"
        keep <- st %in% c("tumor", "normal")              # GIST ausschließen
        d  <- d[, keep]
        d$sample_type <- st[keep]
        rownames(d)[rownames(d) == "C10orf56"] <- "ZCCHC24"   # altes Gensymbol
        # GCclassifier nur auf den Tumoren, je System getrennt
        # (bei > 10 % fehlenden Classifier-Genen bricht classifyGC ab -> Subtyp = NA)
        x <- exprs(d[, d$sample_type == "tumor"]); x[x < 0] <- 0
        tcga_cols <- c("CIN", "EBV", "GS", "MSI")
        d$subtypeTCGA <- d$subtypeACRG <- NA_character_
        resA <- tryCatch(classifyGC(x, method = "ACRG", idType = "SYMBOL", verbose = FALSE),
                         error = function(e) { message("  ", file, " ACRG: ", conditionMessage(e)); NULL })
        resT <- tryCatch(classifyGC(x, method = "TCGA", idType = "SYMBOL", verbose = FALSE),
                         error = function(e) { message("  ", file, " TCGA: ", conditionMessage(e)); NULL })
        if (!is.null(resA)) d$subtypeACRG[d$sample_type == "tumor"] <- recode_acrg(resA$subtype)
        if (!is.null(resT)) {
                P <- sapply(tcga_cols, function(k) as.numeric(sub("^<\\s*", "", resT[[k]])))
                d$subtypeTCGA[d$sample_type == "tumor"] <- tcga_cols[max.col(P, ties.method = "first")]
        }
        d$GroupTCGA <- ifelse(d$sample_type == "normal", "Normal", d$subtypeTCGA)
        d$GroupACRG <- ifelse(d$sample_type == "normal", "Normal", d$subtypeACRG)
        d
}
init_list  <- lapply(init_files, prep_init)
viper_init <- lapply(init_list, function(d) viper(d, regT, method = "scale", verbose = FALSE))

# Test je Subtyp vs. Normal
test_vs_normal <- function(values, group, levels) {
        bind_rows(lapply(setdiff(levels, "Normal"), function(lv) {
                x <- values[group %in% lv];       x <- x[!is.na(x)]
                y <- values[group %in% "Normal"]; y <- y[!is.na(y)]
                if (length(x) < 3 || length(y) < 3) return(NULL)
                w1 <- wilcox.test(x, y, alternative = "greater", exact = FALSE)
                w2 <- wilcox.test(x, y, exact = FALSE)
                data.frame(Group = lv, n = length(x), n_normal = length(y),
                           median_diff  = median(x) - median(y),
                           cliffs_delta = 2 * as.numeric(w2$statistic) / (length(x) * length(y)) - 1,
                           p_greater    = w1$p.value)
        }))
}

lv_tcga <- c("Normal", "GS", "CIN", "MSI", "EBV")
lv_acrg <- c("Normal", "EMT", "MSS/TP53neg", "MSS/TP53pos", "MSI")

zc_results <- bind_rows(lapply(names(init_list), function(coh) {
        d <- init_list[[coh]]; v <- viper_init[[coh]]
        out <- list(
                test_vs_normal(exprs(v)["ZCCHC24", ], d$GroupTCGA, lv_tcga) %>% mutate(System = "TCGA", Ebene = "VIPER"),
                test_vs_normal(exprs(v)["ZCCHC24", ], d$GroupACRG, lv_acrg) %>% mutate(System = "ACRG", Ebene = "VIPER"))
        if ("ZCCHC24" %in% rownames(d)) out <- c(out, list(
                test_vs_normal(exprs(d)["ZCCHC24", ], d$GroupTCGA, lv_tcga) %>% mutate(System = "TCGA", Ebene = "mRNA"),
                test_vs_normal(exprs(d)["ZCCHC24", ], d$GroupACRG, lv_acrg) %>% mutate(System = "ACRG", Ebene = "mRNA")))
        bind_rows(out) %>% mutate(Cohort = coh)
})) %>%
        group_by(Ebene, System) %>%
        mutate(FDR = p.adjust(p_greater, "BH")) %>%
        ungroup() %>%
        select(Cohort, Ebene, System, Group, n, n_normal, median_diff, cliffs_delta, p_greater, FDR)

# Violinplot im Stil von Fig. 4: Normal als Referenz, Sterne = FDR (Subtyp > Normal)
plot_vs_normal <- function(values_list, group_list, levels, res, ebene, system,
                           ylab = "VIPER Activity (NES)", gene = "ZCCHC24") {
        df <- bind_rows(lapply(names(values_list), function(coh) data.frame(
                Cohort = coh, Value = as.numeric(values_list[[coh]]), Group = group_list[[coh]]))) %>%
                filter(Group %in% levels) %>%
                mutate(Group  = factor(Group, levels = levels),
                       Cohort = factor(Cohort, levels = names(values_list)))
        lab <- res %>%
                filter(Ebene == ebene, System == system, Cohort %in% names(values_list)) %>%
                mutate(stars  = case_when(FDR < 0.001 ~ "***", FDR < 0.01 ~ "**", FDR < 0.05 ~ "*", TRUE ~ "ns"),
                       Group  = factor(Group, levels = levels),
                       Cohort = factor(Cohort, levels = names(values_list)))
        cols <- setNames(c("grey75", "#C0392B", "#2B5C8F", "#2E8B57", "#7D3C98"), levels)
        ggplot(df, aes(Group, Value, fill = Group)) +
                geom_violin(trim = FALSE, alpha = 0.75, color = "black", linewidth = 0.35, scale = "width") +
                geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, linewidth = 0.4) +
                geom_text(data = lab, aes(x = Group, y = Inf, label = stars),
                          vjust = 1.3, size = 3.2, inherit.aes = FALSE) +
                facet_wrap(~ Cohort, nrow = 1, scales = "free_y") +
                scale_fill_manual(values = cols) +
                scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
                labs(title    = sprintf("%s: %s-Subtypen vs. Normalgewebe (%s)", gene, system, ebene),
                     subtitle = "Wilcoxon einseitig (Subtyp > Normal), BH-FDR: * <0.05, ** <0.01, *** <0.001",
                     x = NULL, y = ylab) +
                theme_classic(base_size = 10) +
                theme(plot.title       = element_text(face = "bold"),
                      legend.position  = "none",
                      axis.text.x      = element_text(angle = 35, hjust = 1, face = "bold", color = "black"),
                      strip.background = element_rect(fill = "grey95", color = "grey70"),
                      strip.text       = element_text(face = "bold"))
}

# Kohorten ohne Subtyp-Calls (Shanxi: zu viele fehlende Classifier-Gene) nicht plotten
classified <- names(init_list)[sapply(init_list, function(d) any(!is.na(d$subtypeTCGA)))]
init_list  <- init_list[classified]; viper_init <- viper_init[classified]

vip_zc   <- lapply(viper_init, function(v) exprs(v)["ZCCHC24", ])
grp_T    <- lapply(init_list, `[[`, "GroupTCGA")
grp_A    <- lapply(init_list, `[[`, "GroupACRG")
has_mrna <- names(init_list)[sapply(init_list, function(d) "ZCCHC24" %in% rownames(d))]
mrna_zc  <- lapply(init_list[has_mrna], function(d) exprs(d)["ZCCHC24", ])

p_zc_viper_T <- plot_vs_normal(vip_zc, grp_T, lv_tcga, zc_results, "VIPER", "TCGA")
p_zc_viper_A <- plot_vs_normal(vip_zc, grp_A, lv_acrg, zc_results, "VIPER", "ACRG")
p_zc_mrna_T  <- plot_vs_normal(mrna_zc, grp_T[has_mrna], lv_tcga, zc_results, "mRNA", "TCGA",
                               ylab = "mRNA (log2)")
fig_zc_normal <- p_zc_viper_T / p_zc_viper_A / p_zc_mrna_T
fig_zc_normal
