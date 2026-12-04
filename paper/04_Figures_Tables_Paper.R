# ==============================================================================
# 04_Figures_Tables_Paper.R
# Tabellen + Abbildungen (Fig 1-6). Input: exprData/, ARACNe/, VIPER/, msviper_big. Output: output/paperPlots.rds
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


fig4a
fig4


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

