#02_functions_Paper

library(ggalluvial)
library(ggplot2)
library(dplyr)
library(forcats)
library(Biobase)
library(viper)

plot_sankey_pair <- function(data, sys1, sys2, title = "") {
        df_counts <- data %>%
                filter(!is.na(.data[[sys1]]), !is.na(.data[[sys2]])) %>%
                count(.data[[sys1]], .data[[sys2]]) %>%
                mutate(
                        across(all_of(c(sys1, sys2)), forcats::fct_rev)
                )
        
        ggplot(df_counts, aes(axis1 = .data[[sys1]], axis2 = .data[[sys2]], y = n)) +
                geom_alluvium(aes(fill = .data[[sys1]]), width = 1/3, alpha = 0.75, aes.bind = "flows") +
                geom_stratum(width = 1/3, fill = "grey96", color = "grey30", linewidth = 0.4) +
                geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3, fontface = "bold") +
                scale_x_discrete(limits = c(sys1, sys2), expand = c(0.18, 0.05)) +
                scale_y_reverse() +
                scale_fill_brewer(palette = "Set2", direction = -1) +
                labs(title = title, y = "Patients (n)") +
                theme_minimal(base_size = 11) +
                theme(
                        legend.position = "none",
                        panel.grid      = element_blank(),
                        axis.text.y     = element_blank(),
                        axis.ticks.y    = element_blank(),
                        axis.text.x     = element_text(face = "bold", size = 11),
                        plot.title      = element_text(hjust = 0.5, face = "bold", size = 12)
                )
}


#---------------------run_msviper_subtypes_parallel-----------------------------
# this function calculates msVIPER Signatures in parallel for various subtypes
run_msviper_subtypes_parallel <- function(eset, 
                                          subtype_col, 
                                          tf_network, 
                                          per = 100, 
                                          target_subtype = NULL,
                                          selected_subtypes = NULL,
                                          min_samples = 10) {
        
        # 1. Aktuellen Zustand sichern
        library(Biobase)
        library(future)
        library(viper)
        old_plan <- plan()
        
        # 2. Beim Beenden der Funktion den alten Zustand wiederherstellen
        on.exit(plan(old_plan))
        
        # 3. Callr-Turbo und Apply für parallele Verarbeitung aktivieren
        library(future.callr)
        library(future.apply)
        plan(callr)
        
        sample_subtypes <- as.character(pData(eset)[[subtype_col]])
        subtype_counts <- table(sample_subtypes)
        valid_subtypes <- names(subtype_counts[subtype_counts >= min_samples])
        
        dropped_subtypes <- setdiff(names(subtype_counts), valid_subtypes)
        if (length(dropped_subtypes) > 0) {
                message("Folgende Subtypen wurden wegen zu geringer Probengröße (< ", min_samples, ") ausgeschlossen:")
                for (ds in dropped_subtypes) {
                        message("  - ", ds, " (n = ", subtype_counts[ds], ")")
                }
        }
        
        # MODIFIZIERT: Unterstützt jetzt einen Vektor für target_subtype
        if (!is.null(target_subtype)) {
                # Prüfen, welche der Ziel-Subtypen gültig sind
                invalid_targets <- setdiff(target_subtype, valid_subtypes)
                if (length(invalid_targets) > 0) {
                        stop(paste("Folgende target_subtypes erfüllen nicht die Mindestgröße oder existieren nicht:", 
                                   paste(invalid_targets, collapse = ", ")))
                }
                subtypes_to_process <- target_subtype
        } else if (!is.null(selected_subtypes)) {
                subtypes_to_process <- intersect(selected_subtypes, valid_subtypes)
                if (length(subtypes_to_process) == 0) {
                        stop("Keiner der übergebenen 'selected_subtypes' erfüllt die Mindestgröße von ", min_samples)
                }
        } else {
                subtypes_to_process <- valid_subtypes
        }
        
        # Der Ryzen rechnet nun alle Subtypen im Vektor parallel im Hintergrund
        results <- future_lapply(subtypes_to_process, function(st) {
                
                others <- setdiff(valid_subtypes, st)
                if (length(others) == 0) return(NULL)
                
                sig <- rowTtest(eset, subtype_col, st, others)
                sig_vector <- (qnorm(sig$p.value / 2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
                
                nm <- ttestNull(eset, subtype_col, st, others, per = per, verbose = FALSE)
                ms <- msviper(sig_vector, tf_network, nm, verbose = FALSE)
                
                return(ms)
        }, future.seed = 12345) 
        
        names(results) <- subtypes_to_process
        results <- results[!sapply(results, is.null)]
        
        return(results)
}

# this function calculates msVIPER Signatures in parallel for one subtype over various dsets
run_msviper_cohorts_parallel <- function(eset_list,
                                         regulon_list,
                                         subtype_col,
                                         target_subtype,
                                         per = 1000,
                                         min_samples = 10) {
        
        # 1. Save current future plan and restore on exit
        old_plan <- future::plan()
        on.exit(future::plan(old_plan), add = TRUE)
        
        # Validate matching names between eset_list and regulon_list
        cohort_names <- names(eset_list)
        if (is.null(cohort_names) || !all(cohort_names %in% names(regulon_list))) {
                stop("Both 'eset_list' and 'regulon_list' must be named lists with matching cohort names.")
        }
        
        # 2. Activate fast multisession parallelization across cohorts
        n_workers <- min(length(cohort_names), max(1, future::availableCores() - 1))
        if (n_workers > 1) {
                future::plan(future::multisession, workers = n_workers)
        } else {
                future::plan(future::sequential)
        }
        
        # 3. Compute target_subtype vs. others across all cohorts in parallel
        results <- future.apply::future_lapply(cohort_names, function(cohort) {
                eset       <- eset_list[[cohort]]
                tf_network <- regulon_list[[cohort]]
                
                # Determine valid subtypes meeting minimum sample size
                sample_subtypes <- as.character(Biobase::pData(eset)[[subtype_col]])
                subtype_counts  <- table(sample_subtypes, useNA = "no")
                valid_subtypes  <- names(subtype_counts[subtype_counts >= min_samples])
                
                # Skip cohort gracefully if target subtype is missing or too small
                if (!target_subtype %in% valid_subtypes) {
                        n_found <- ifelse(target_subtype %in% names(subtype_counts), subtype_counts[target_subtype], 0)
                        warning(sprintf("[%s] Skipped: '%s' has insufficient samples (n = %d < %d).",
                                        cohort, target_subtype, n_found, min_samples))
                        return(NULL)
                }
                
                others <- setdiff(valid_subtypes, target_subtype)
                if (length(others) == 0) {
                        warning(sprintf("[%s] Skipped: No valid comparison group ('others') available.", cohort))
                        return(NULL)
                }
                
                # Compute differential signature, null model, and msVIPER (cores = 1 avoids thread contention)
                sig        <- viper::rowTtest(eset, subtype_col, target_subtype, others)
                sig_vector <- (qnorm(sig$p.value / 2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
                
                nm <- viper::ttestNull(eset, subtype_col, target_subtype, others, per = per, verbose = FALSE)
                ms <- viper::msviper(sig_vector, tf_network, nm, cores = 1, verbose = FALSE)
                
                return(ms)
        }, future.seed = 12345)
        
        names(results) <- cohort_names
        
        # Drop NULL entries from cohorts where target_subtype was skipped
        return(Filter(Negate(is.null), results))
}
# this function calculates cox regression on an Expressionset
run_gene_cox <- function(gene_expression, 
                         surv_data, time_col, event_col, confounders) {
        # Gen-Expression in die Metadaten integrieren
        surv_data$gene <- gene_expression
        
        # Formel dynamisch erstellen: Surv(time, event) ~ gene + confounder1 + confounder2 ...
        formula_str <- paste0("Surv(", time_col, ", ", event_col, ") ~ gene + ", 
                              paste(confounders, collapse = " + "))
        
        # Cox-Modell fitten
        fit <- survival::coxph(as.formula(formula_str), data = surv_data)
        
        # Extrahiere Koeffizienten, Hazard Ratio und p-Wert
        sum_fit <- summary(fit)
        
        # Das Gen steht in der ersten Zeile der Ergebnistabelle
        res <- c(
                HR = sum_fit$conf.int[1, 1],      # Hazard Ratio
                P  = sum_fit$coefficients[1, 5],  # p-Wert für das Gen
                Z  = sum_fit$coefficients[1, 4]   # z-Score
        )
        return(res)
}


# this function aggregates the msVIPER Signatures over all cohorts--------------
combine_msviper_stouffer <- function(msSubtypeList, cohort_sizes, min_cohorts = 3) {
        cohorts <- names(msSubtypeList)
        w       <- sqrt(cohort_sizes[cohorts])
        
        # 1. Extract NES and p-value matrices across all unique Master Regulators
        all_mrs <- unique(unlist(lapply(msSubtypeList, function(x) names(x$es$nes))))
        nes_mat <- sapply(msSubtypeList, function(x) x$es$nes[all_mrs])
        p_mat   <- sapply(msSubtypeList, function(x) x$es$p.value[all_mrs])
        rownames(nes_mat) <- rownames(p_mat) <- all_mrs
        
        # 2. Compute cohort-specific BH-adjusted FDRs before filtering
        fdr_mat <- apply(p_mat, 2, p.adjust, method = "BH")
        
        # 3. Filter for regulators present in at least 'min_cohorts'
        keep    <- rowSums(!is.na(nes_mat)) >= min_cohorts
        nes_mat <- nes_mat[keep, , drop = FALSE]
        p_mat   <- p_mat[keep, , drop = FALSE]
        fdr_mat <- fdr_mat[keep, , drop = FALSE]
        
        # 4. Vectorized weighted Stouffer's Z-score and sample-size weighted NES
        W <- sweep(is.finite(nes_mat), 2, w, `*`) # Weight matrix (0 where MR is NA)
        p_safe <- pmax(p_mat, 1e-16)
        z_mat  <- qnorm(1 - p_safe / 2) * sign(nes_mat)
        
        stouffer_z   <- rowSums(z_mat * W, na.rm = TRUE) / sqrt(rowSums(W^2, na.rm = TRUE))
        meta_p       <- 2 * pnorm(-abs(stouffer_z))
        stouffer_nes <- rowSums(nes_mat * W^2, na.rm = TRUE) / rowSums(W^2, na.rm = TRUE)
        
        # 5. Extract the k-th smallest FDR (where k = min_cohorts) for consistency filtering
        fdr_cutoff <- apply(fdr_mat, 1, function(r) sort(r, na.last = NA)[min_cohorts])
        
        # 6. Assemble and sort final summary table
        colnames(nes_mat) <- paste0(cohorts, "_NES")
        colnames(fdr_mat) <- paste0(cohorts, "_FDR")
        
        res <- data.frame(
                MR            = rownames(nes_mat),
                Stouffer_NES  = stouffer_nes,
                Meta_FDR      = p.adjust(meta_p, method = "BH"),
                FDR_at_cutoff = fdr_cutoff,
                nes_mat,
                fdr_mat,
                row.names     = NULL,
                check.names   = FALSE
        )
        
        res[order(res$Meta_FDR), ]
}


# this function aggregates the msViper subtye and Cox signatures into a Meta-Score table-------
calculate_meta_score <- function(table1, table2, name1 = "GS", name2 = "Survival", fdr_cutoff = 0.05) {
        nes1  <- paste0("NES_", name1)
        nes2  <- paste0("NES_", name2)
        fdr1  <- paste0("FDR_Cutoff_", name1)
        fdr2  <- paste0("FDR_Cutoff_", name2)
        mfdr1 <- paste0("Meta_FDR_", name1)
        mfdr2 <- paste0("Meta_FDR_", name2)
        
        t1_prep <- table1 %>%
                select(MR, !!nes1 := Stouffer_NES, !!fdr1 := FDR_at_cutoff, !!mfdr1 := Meta_FDR)
        
        t2_prep <- table2 %>%
                select(MR, !!nes2 := Stouffer_NES, !!fdr2 := FDR_at_cutoff, !!mfdr2 := Meta_FDR)
        
        t1_prep %>%
                inner_join(t2_prep, by = "MR") %>%
                mutate(
                        # Combined consistency score (positive = concordant direction in subtype & survival)
                        Score = .data[[nes1]] * .data[[nes2]],
                        # Classify significance across both dimensions for plotting
                        Is_Sig = !is.na(.data[[fdr1]]) & .data[[fdr1]] < fdr_cutoff &
                                !is.na(.data[[fdr2]]) & .data[[fdr2]] < fdr_cutoff,
                        Category = case_when(
                                Is_Sig & .data[[nes1]] > 0 & .data[[nes2]] > 0 ~ "Activated / Adverse",
                                Is_Sig & .data[[nes1]] < 0 & .data[[nes2]] < 0 ~ "Repressed / Favorable",
                                TRUE ~ "Not concordant / NS"
                        )
                ) %>%
                arrange(desc(Score))
}




# this function makes a Kaplan Meier Plot--------------------------------------
plot_km <- function(data, zeit, status, group, 
                    title = "Kaplan–Meier Survival") {
        
        if (!all(c(zeit, status, group) %in% names(data))) {
                stop("Eine der angegebenen Spalten existiert nicht im Dataframe.")
        }
        
        df <- data[, c(zeit, status, group)]
        names(df) <- c("time", "status", "group")
        df <- df[complete.cases(df), ]
        
        df$time <- suppressWarnings(as.numeric(df$time))
        dead_labels <- c("Dead", "dead", "DEAD", "1", 1, TRUE, "TRUE", "1:DECEASED")
        df$status_num <- as.numeric(df$status %in% dead_labels)
        df$group <- factor(df$group)
        
        n_groups <- length(levels(df$group))
        
        fit <- survival::survfit(
                survival::Surv(time, status_num) ~ group,
                data = df
        )
        
        # Generische Nature/NPG-inspirierte Palette für beliebig viele Gruppen
        base_colors <- c("#2B5C8F", "#C0392B", "#2E8B57", "#7D3C98", 
                         "#D97724", "#17A589", "#5D6D7E", "#B7950B")
        
        if (n_groups <= length(base_colors)) {
                nat_colors <- base_colors[seq_len(n_groups)]
        } else {
                nat_colors <- grDevices::colorRampPalette(base_colors)(n_groups)
        }
        
        # Legende innen bei <= 3 Gruppen, oben darüber bei >= 4 Gruppen (z.B. CGS1-6)
        leg_pos <- if (n_groups <= 3) c(0.82, 0.88) else "top"
        
        survminer::ggsurvplot(
                fit,
                data         = df,
                pval         = TRUE,
                pval.size    = 3.5,
                pval.coord   = c(0, 0.10),
                size         = 0.85,
                censor.size  = 2.5,
                palette      = nat_colors,
                title        = title,
                xlab         = "Overall Survival (Months)",
                ylab         = "Survival Probability",
                legend.title = "",
                legend.labs  = levels(df$group),
                legend       = leg_pos,
                ggtheme      = ggplot2::theme_classic(base_size = 11) +
                        ggplot2::theme(
                                plot.title        = ggplot2::element_text(size = 11, face = "bold", hjust = 0),
                                axis.title        = ggplot2::element_text(size = 10, color = "black"),
                                axis.text         = ggplot2::element_text(size = 9, color = "black"),
                                legend.background = ggplot2::element_blank(),
                                legend.key.size   = ggplot2::unit(0.4, "cm"),
                                legend.text       = ggplot2::element_text(size = 9)
                        )
        )
}


# this function calculates adjusted cox hazard ratio for subtypes and cohorts and pooled----------------
# 1. Compact multivariable Cox calculation across cohorts and subtypes
calc_forest_cox <- function(data,
                            targets = c(TCGA = "GS", ACRG = "EMT", CGS = "CGS1"),
                            cohorts = c("TCGA", "ACRG", "Yonsei", "Singapore", "Pooled"),
                            confounders = c("Age", "Sex", "AJCC")) {
        
        grid <- expand.grid(sys = names(targets), coh = cohorts, stringsAsFactors = FALSE)
        
        lapply(seq_len(nrow(grid)), function(i) {
                sys <- grid$sys[i]
                coh <- grid$coh[i]
                val <- targets[[sys]]
                
                df_sub <- if (coh == "Pooled") data else filter(data, Cohort == coh)
                df_sub <- df_sub %>%
                        filter(if_all(all_of(c("OS_months", "OS_Status", sys, confounders)), ~ !is.na(.x))) %>%
                        mutate(target_bin = as.numeric(.data[[sys]] == val))
                
                if (sum(df_sub$target_bin) < 5) return(NULL)
                
                rhs <- paste(c("target_bin", confounders, if (coh == "Pooled") "strata(Cohort)"), collapse = " + ")
                fit <- coxph(as.formula(paste("Surv(OS_months, OS_Status) ~", rhs)), data = df_sub)
                
                tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
                        filter(term == "target_bin") %>%
                        transmute(
                                Comparison = sprintf("%s: %s vs. Others", sys, val),
                                Cohort     = coh,
                                HR         = estimate,
                                conf.low   = conf.low,
                                conf.high  = conf.high,
                                P          = p.value,
                                N_target   = sum(df_sub$target_bin),
                                N_total    = nrow(df_sub)
                        )
        }) %>%
                bind_rows() %>%
                mutate(
                        Comparison = factor(Comparison, levels = sprintf("%s: %s vs. Others", names(targets), targets)),
                        Cohort     = factor(Cohort, levels = rev(cohorts)),
                        Is_Pooled  = ifelse(Cohort == "Pooled", "Pooled", "Single")
                )
}

# this function generates the forest plot based on table (function "calculate-forest_cox")
# Compact publication-ready Forest Plot

plot_forest_cox <- function(df, 
                            title = "Multivariable Cox Regression 
                            (Adjusted for Age, Sex, AJCC)") {
        df <- df %>%
                mutate(
                        p_txt = ifelse(P < 0.001, "p < 0.001", sprintf("p = %.3f", P)),
                        label = sprintf("%.2f [%.2f–%.2f], %s (n=%d/%d)", HR, conf.low, conf.high, p_txt, N_target, N_total)
                )
        
        ggplot(df, aes(x = HR, y = Cohort, color = Is_Pooled)) +
                geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
                geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.22, linewidth = 0.7) +
                geom_point(aes(shape = Is_Pooled, size = Is_Pooled)) +
                geom_text(aes(label = label, x = conf.high, fontface = ifelse(Is_Pooled == "Pooled", "bold", "plain")),
                          hjust = -0.08, size = 3, color = "black") +
                facet_grid(Comparison ~ ., scales = "free_y", space = "free_y") +
                scale_x_log10(expand = expansion(mult = c(0.08, 0.58))) +
                scale_color_manual(values = c(Single = "#2B5C8F", Pooled = "#C0392B")) +
                scale_shape_manual(values = c(Single = 16, Pooled = 18)) +
                scale_size_manual(values = c(Single = 2.8, Pooled = 4.2)) +
                labs(title = title, x = "Hazard Ratio (95% CI, log scale)", y = NULL) +
                theme_classic(base_size = 11) +
                theme(
                        plot.title         = element_text(size = 11, face = "bold"),
                        strip.background   = element_rect(fill = "grey95", color = "grey70"),
                        strip.text.y       = element_text(angle = 0, face = "bold", hjust = 0),
                        panel.grid.major.x = element_line(color = "grey92"),
                        legend.position    = "none",
                        panel.border = element_rect(color = "grey80", fill = NA, linewidth = 0.5),
                        panel.spacing.y = unit(0.6, "lines")
                ) +
                coord_cartesian(clip = "off")
}


# this function plots the subtype enrichment NES vs. survival Enrichment--------
library(ggplot2)
library(ggrepel)
plot_mr_quadrant <- function(meta_df,
                             name1 = "GS",
                             name2 = "Survival",
                             top_n_activated = 5,
                             top_n_repressed = 5,
                             highlight_genes = NULL,
                             title = "Integrative Master Regulator Prioritization") {
        
        nes1_col <- paste0("NES_", name1)
        nes2_col <- paste0("NES_", name2)
        
        # Select top N activated and top N repressed hits separately
        top_act <- meta_df %>%
                filter(Category == "Activated / Adverse") %>%
                arrange(desc(Score)) %>%
                slice_head(n = top_n_activated)
        
        top_rep <- meta_df %>%
                filter(Category == "Repressed / Favorable") %>%
                arrange(desc(Score)) %>%
                slice_head(n = top_n_repressed)
        
        label_df <- bind_rows(top_act, top_rep)
        
        # Optionally append explicit candidate genes without duplicates
        if (!is.null(highlight_genes)) {
                extra_df <- meta_df %>% filter(MR %in% highlight_genes)
                label_df <- bind_rows(label_df, extra_df) %>% distinct(MR, .keep_all = TRUE)
        }
        
        ggplot(meta_df, aes(x = .data[[nes1_col]], y = .data[[nes2_col]])) +
                geom_hline(yintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.5) +
                geom_vline(xintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.5) +
                # Background and concordant points
                geom_point(aes(color = Category, size = abs(Score), alpha = Category)) +
                # Black outline ring around labeled genes
                #geom_point(data = label_df, shape = 21, size = 4.0, stroke = 1.0, color = "black", fill = NA) +
                # Solid black italic labels with leader lines for high readability
                geom_text_repel(
                        data          = label_df,
                        aes(label     = MR),
                        color         = "black",
                        fontface      = "bold.italic",
                        size          = 3.4,
                        box.padding   = 0.55,
                        point.padding = 0.6,
                        segment.color = "grey35",
                        segment.size  = 0.4,
                        min.segment.length = 0,
                        max.overlaps  = Inf
                ) +
                scale_color_manual(
                        values = c(
                                "Activated / Adverse"   = "#C0392B",
                                "Repressed / Favorable" = "#2B5C8F",
                                "Not concordant / NS"   = "grey75"
                        ),
                        name = "Concordance (FDR < 0.05)"
                ) +
                scale_alpha_manual(
                        values = c("Activated / Adverse" = 0.85, "Repressed / Favorable" = 0.85, "Not concordant / NS" = 0.35),
                        guide  = "none"
                ) +
                scale_size_continuous(range = c(1.5, 5), name = "|Meta-Score|") +
                labs(
                        title = title,
                        x     = sprintf("Subtype Enrichment (Stouffer NES: %s vs. Others)", name1),
                        y     = sprintf("Prognostic Enrichment (Stouffer NES: %s)", name2)
                ) +
                theme_classic(base_size = 11) +
                theme(
                        plot.title      = element_text(size = 11, face = "bold"),
                        axis.title      = element_text(size = 10, color = "black"),
                        axis.text       = element_text(size = 9.5, color = "black"),
                        legend.position = "right"
                )
}



library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# Helper function to build one clean dotplot panel with its own optimal NES/FDR scale
make_single_dotplot <- function(df, genes, analysis_title, cohorts = c("TCGA", "ACRG", "Yonsei", "Singapore"),
                                fdr_cutoff = 0.05, show_y = TRUE, show_sig_sub = FALSE) {
        
        # Select strictly the 4 cohort columns (fixes the spurious 'NA' column)
        nes_cols <- paste0(cohorts, "_NES")
        fdr_cols <- paste0(cohorts, "_FDR")
        
        plot_df <- df %>%
                filter(MR %in% genes) %>%
                select(MR, any_of(c(nes_cols, fdr_cols))) %>%
                pivot_longer(
                        cols          = -MR,
                        names_to      = c("Cohort", ".value"),
                        names_pattern = "^(.+)_(NES|FDR)$"
                ) %>%
                mutate(
                        MR          = factor(MR, levels = rev(genes)),
                        Cohort      = factor(Cohort, levels = cohorts),
                        negLog10FDR = -log10(pmax(FDR, 1e-10)),
                        Sig_Label   = ifelse(!is.na(FDR) & FDR < fdr_cutoff, "*", "")
                )
        
        # Symmetric color limits tailored to this specific analysis
        max_nes <- max(abs(plot_df$NES), na.rm = TRUE)
        
        p <- ggplot(plot_df, aes(x = Cohort, y = MR)) +
                geom_point(aes(size = negLog10FDR, fill = NES), shape = 21, color = "black", stroke = 0.5, na.rm = TRUE) +
                geom_text(aes(label = Sig_Label), vjust = 0.78, size = 4.2, fontface = "bold", color = "white", na.rm = TRUE) +
                scale_fill_gradient2(
                        low      = "#2B5C8F",
                        mid      = "white",
                        high     = "#C0392B",
                        midpoint = 0,
                        limits   = c(-max_nes, max_nes),
                        name     = paste0("NES\n(", analysis_title, ")")
                ) +
                scale_size_continuous(range = c(2.5, 7.5), name = expression(-log[10](FDR))) +
                labs(
                        title    = analysis_title,
                        subtitle = if (show_sig_sub) sprintf("* FDR < %.2f", fdr_cutoff) else " ",
                        x        = NULL,
                        y        = NULL
                ) +
                theme_classic(base_size = 11) +
                theme(
                        plot.title       = element_text(size = 10.5, face = "bold", hjust = 0.5),
                        plot.subtitle    = element_text(size = 8.5, color = "grey30"),
                        axis.text.x      = element_text(angle = 35, hjust = 1, face = "bold", color = "black"),
                        axis.text.y      = if (show_y) element_text(face = "italic", color = "black", size = 10) else element_blank(),
                        axis.ticks.y     = if (show_y) element_line() else element_blank(),
                        panel.grid.major = element_line(color = "grey93", linewidth = 0.4),
                        legend.key.height = unit(0.35, "cm"),
                        legend.title     = element_text(size = 8.5),
                        legend.text      = element_text(size = 8)
                )
        
        return(p)
}




# QC check PCA / MDS Plots------------------------------------------------------
plot_cohort_mds <- function(dset, var_name, title = "MDS Plot", legend_pos = "topright") {
        groups <- as.factor(Biobase::pData(dset)[[var_name]])
        coord  <- limma::plotMDS(Biobase::exprs(dset), gene.selection = "common", plot = FALSE)
        
        limma::plotMDS(coord, col = as.numeric(groups), pch = 19, labels = NULL,
                       xlim = extendrange(coord$x, f = 0.15), main = title)
        
        legend(legend_pos, legend = levels(groups), col = 1:nlevels(groups), 
               pch = 19, cex = 0.8, bg = "white")
}

plot_cohort_pca <- function(dset, var_name, title = "PCA Plot", legend_pos = "topright", pc_x = 1, pc_y = 2) {
        groups  <- as.factor(Biobase::pData(dset)[[var_name]])
        pca     <- prcomp(t(Biobase::exprs(dset)), scale. = FALSE)
        var_exp <- round(100 * summary(pca)$importance[2, ], 1)
        
        plot(pca$x[, pc_x], pca$x[, pc_y], col = as.numeric(groups), pch = 19,
             xlim = extendrange(pca$x[, pc_x], f = 0.15),
             xlab = paste0("PC", pc_x, " (", var_exp[pc_x], "%)"),
             ylab = paste0("PC", pc_y, " (", var_exp[pc_y], "%)"),
             main = title)
        
        legend(legend_pos, legend = levels(groups), col = 1:nlevels(groups), 
               pch = 19, cex = 0.8, bg = "white")
}

# Violin Plots------------------------------------------------------------------
#-------------------------------------------------------------------------------

library(ggplot2)
library(dplyr)

plot_viper_violin <- function(v_set,
                              gene_name,
                              main_col = "subtypeTCGA",
                              main_levels = c("GS", "CIN", "MSI", "EBV"),
                              comp_col = "subtypeCGS",
                              comp_val = "CGS1",
                              title = NULL) {
        
        if (!gene_name %in% rownames(exprs(v_set))) {
                stop(paste("Gene", gene_name, "not found in VIPER matrix!"))
        }
        
        pd <- pData(v_set) %>%
                mutate(NES = as.numeric(exprs(v_set)[gene_name, ]))
        
        # Handle potential column typo ("subypteCGS" vs "subtypeCGS") gracefully
        if (!is.null(comp_col) && !comp_col %in% colnames(pd) && "subypteCGS" %in% colnames(pd)) {
                comp_col <- "subypteCGS"
        }
        
        # Helper to compute exact Cliff's delta (-1 to +1) for target vs. rest
        calc_cliffs_delta <- function(vals_target, vals_other) {
                vals_target <- vals_target[!is.na(vals_target)]
                vals_other  <- vals_other[!is.na(vals_other)]
                if (length(vals_target) < 2 || length(vals_other) < 2) return(NA_real_)
                wt <- wilcox.test(vals_target, vals_other, exact = FALSE)
                auroc <- as.numeric(wt$statistic) / (length(vals_target) * length(vals_other))
                return(2 * auroc - 1)
        }
        
        # 1. Main classification groups (e.g., TCGA subtypes or CCLE Tan subtypes)
        df_main <- pd %>%
                filter(!is.na(.data[[main_col]]), .data[[main_col]] %in% main_levels) %>%
                mutate(Plot_Group = as.character(.data[[main_col]]))
        
        # Cliff's delta for the primary reference group (first element of main_levels, e.g., GS or G-DIF) vs. other main groups
        ref_main <- main_levels[1]
        d_main <- calc_cliffs_delta(
                df_main$NES[df_main$Plot_Group == ref_main],
                df_main$NES[df_main$Plot_Group != ref_main]
        )
        delta_label <- sprintf("%s: \u03b4 = %.2f", ref_main, d_main)
        
        # 2. Optional comparison group (e.g., CGS1 vs. all other CGS classes)
        if (!is.null(comp_col) && !is.null(comp_val) && comp_col %in% colnames(pd)) {
                df_comp <- pd %>%
                        filter(!is.na(.data[[comp_col]]), .data[[comp_col]] == comp_val) %>%
                        mutate(Plot_Group = comp_val)
                
                plot_df <- bind_rows(df_main, df_comp)
                all_levels <- c(main_levels, comp_val)
                
                # Cliff's delta for comp_val vs. all other non-NA samples in comp_col
                df_comp_all <- pd %>% filter(!is.na(.data[[comp_col]]))
                d_comp <- calc_cliffs_delta(
                        df_comp_all$NES[df_comp_all[[comp_col]] == comp_val],
                        df_comp_all$NES[df_comp_all[[comp_col]] != comp_val]
                )
                delta_label <- paste0(delta_label, sprintf("  |  %s: \u03b4 = %.2f", comp_val, d_comp))
        } else {
                plot_df <- df_main
                all_levels <- main_levels
        }
        
        plot_df <- plot_df %>%
                mutate(Plot_Group = factor(Plot_Group, levels = all_levels))
        
        # Assign Nature/NPG colors (Amber reserved for CGS1 when present)
        npg_base <- c("#C0392B", "#2B5C8F", "#2E8B57", "#7D3C98")
        fill_colors <- if (!is.null(comp_val)) {
                c(npg_base[seq_along(main_levels)], "#D97724")
        } else {
                npg_base[seq_along(main_levels)]
        }
        
        ggplot(plot_df, aes(x = Plot_Group, y = NES, fill = Plot_Group)) +
                geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
                {if (!is.null(comp_val)) geom_vline(xintercept = length(main_levels) + 0.5, linetype = "dotted", color = "grey50")} +
                geom_violin(trim = FALSE, alpha = 0.75, color = "black", linewidth = 0.4, scale = "width") +
                geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, color = "black", linewidth = 0.45) +
                scale_fill_manual(values = fill_colors) +
                annotate("text", x = 0.55, y = Inf, label = delta_label, hjust = 0, vjust = 1.4, size = 3.0, color = "grey15", fontface = "bold") +
                scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
                labs(
                        title = ifelse(is.null(title), gene_name, title),
                        x     = NULL,
                        y     = "VIPER Activity (NES)"
                ) +
                theme_classic(base_size = 11) +
                theme(
                        plot.title      = element_text(size = 11, face = "bold.italic", hjust = 0),
                        axis.text.x     = element_text(face = "bold", color = "black", size = 9.5),
                        axis.text.y     = element_text(color = "black", size = 9.5),
                        axis.title.y    = element_text(size = 10, color = "black"),
                        legend.position = "none"
                )
}


#--------------Fig 5: Gene specific survival: KM Plots / Cox ratios-------------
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


#fig 5-----------------Dotplot--------------------------------------------------
plot_cox_dotplot <- function(res_df, 
                             use_fdr = FALSE, 
                             title = "Prognostic Impact across Subtypes") {
        
        df_plot <- res_df %>%
                mutate(
                        log2HR = log2(HR_cont),
                        p_use  = if (use_fdr && "FDR_cont" %in% names(res_df)) FDR_cont else p_cont,
                        neg_log10_p = -log10(pmax(p_use, 1e-10)),
                        is_sig = p_use < 0.05
                )
        
        ggplot(df_plot, aes(x = Subgroup, y = Gene)) +
                # Alle Punkte (Füllung = log2HR, Größe = Signifikanz)
                geom_point(aes(fill = log2HR, size = neg_log10_p), shape = 21, color = "grey75", stroke = 0.5) +
                # Signifikante Treffer (p < 0.05) mit klarem schwarzen Rand hervorheben
                geom_point(data = filter(df_plot, is_sig), aes(size = neg_log10_p), shape = 21, fill = NA, color = "black", stroke = 1.1) +
                scale_fill_gradient2(
                        low = "#2B5C8F", mid = "white", high = "#C0392B", midpoint = 0,
                        name = "log2(HR)"
                ) +
                scale_size_continuous(
                        range = c(2.5, 8.5),
                        name = if (use_fdr) "-log10(FDR)" else "-log10(p)"
                ) +
                labs(title = title, x = "", y = "") +
                theme_classic(base_size = 11) +
                theme(
                        plot.title  = element_text(size = 11, face = "bold", hjust = 0),
                        axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 10),
                        axis.text.y = element_text(color = "black", face = "italic", size = 10),
                        panel.grid.major = element_line(color = "grey92", linewidth = 0.4)
                )
}


# ---- übernommen aus scripts/00_Generic_functions.R (für Fig. 5) ----
scan_genes_by_group <- function(viper_list, genes, split_col, 
                                time_col = "OS_months", 
                                status_col = "OS_Status",
                                covariates = NULL, 
                                method = c("median", "optimal"), 
                                min_n = 15) {
        method <- match.arg(method)
        
        all_genes_res <- lapply(genes, function(gene) {
                
                cohort_res <- lapply(names(viper_list), function(cohort_name) {
                        eset <- viper_list[[cohort_name]]
                        
                        if (!gene %in% rownames(exprs(eset)) || !all(c(split_col, time_col, status_col) %in% names(pData(eset)))) {
                                return(NULL)
                        }
                        
                        subgroups <- sort(unique(na.omit(as.character(pData(eset)[[split_col]]))))
                        
                        sub_res <- lapply(subgroups, function(sg) {
                                eset_sub <- eset[, !is.na(pData(eset)[[split_col]]) & as.character(pData(eset)[[split_col]]) == sg]
                                if (ncol(eset_sub) < min_n) return(NULL)
                                
                                eset_sub <- tryCatch(
                                        add_risk_group(eset_sub, gene = gene, method = method),
                                        error = function(e) NULL
                                )
                                if (is.null(eset_sub)) return(NULL)
                                
                                df <- pData(eset_sub)
                                score_col <- paste0(gene, "_score")
                                group_col <- paste0(gene, "_group")
                                
                                valid_covs <- c()
                                if (!is.null(covariates)) {
                                        for (cov in covariates) {
                                                if (cov %in% names(df)) {
                                                        vals <- na.omit(df[[cov]])
                                                        if (length(unique(vals)) >= 2 && length(vals) >= min_n) {
                                                                valid_covs <- c(valid_covs, cov)
                                                        }
                                                }
                                        }
                                }
                                
                                needed_cols <- c(time_col, status_col, score_col, group_col, valid_covs)
                                df_clean <- df[complete.cases(df[, needed_cols]), ]
                                
                                if (nrow(df_clean) < min_n || sum(df_clean[[status_col]] == 1) < 3) return(NULL)
                                
                                valid_covs <- valid_covs[sapply(valid_covs, function(c) length(unique(df_clean[[c]])) >= 2)]
                                cov_string <- if (length(valid_covs) > 0) paste("+", paste(valid_covs, collapse = " + ")) else ""
                                
                                fml_cont <- as.formula(paste0("Surv(", time_col, ", ", status_col, ") ~ ", score_col, " ", cov_string))
                                fit_cont <- tryCatch(coxph(fml_cont, data = df_clean), error = function(e) NULL)
                                
                                fit_bin <- NULL
                                if (length(unique(df_clean[[group_col]])) >= 2) {
                                        fml_bin <- as.formula(paste0("Surv(", time_col, ", ", status_col, ") ~ ", group_col, " ", cov_string))
                                        fit_bin <- tryCatch(coxph(fml_bin, data = df_clean), error = function(e) NULL)
                                }
                                
                                if (is.null(fit_cont)) return(NULL)
                                s_cont <- summary(fit_cont)
                                s_bin  <- if (!is.null(fit_bin)) summary(fit_bin) else NULL
                                
                                data.frame(
                                        Gene            = gene,
                                        Cohort          = cohort_name,
                                        Subgroup        = sg,
                                        Covariates_used = if (length(valid_covs) > 0) paste(valid_covs, collapse = ", ") else "None (univariate)",
                                        N_total         = fit_cont$n,
                                        N_events        = fit_cont$nevent,
                                        HR_cont         = round(s_cont$conf.int[1, "exp(coef)"], 2),
                                        CI_low_cont     = round(s_cont$conf.int[1, "lower .95"], 2),
                                        CI_high_cont    = round(s_cont$conf.int[1, "upper .95"], 2),
                                        p_cont          = signif(s_cont$coefficients[1, "Pr(>|z|)"], 3),
                                        HR_bin          = if (!is.null(s_bin)) round(s_bin$conf.int[1, "exp(coef)"], 2) else NA_real_,
                                        CI_low_bin      = if (!is.null(s_bin)) round(s_bin$conf.int[1, "lower .95"], 2) else NA_real_,
                                        CI_high_bin     = if (!is.null(s_bin)) round(s_bin$conf.int[1, "upper .95"], 2) else NA_real_,
                                        p_bin           = if (!is.null(s_bin)) signif(s_bin$coefficients[1, "Pr(>|z|)"], 3) else NA_real_,
                                        stringsAsFactors = FALSE
                                )
                        })
                        bind_rows(sub_res)
                })
                bind_rows(cohort_res)
        })
        
        final_df <- bind_rows(all_genes_res)
        
        if (nrow(final_df) > 0 && length(genes) > 1) {
                final_df <- final_df %>%
                        group_by(Cohort, Subgroup) %>%
                        mutate(
                                FDR_cont = signif(p.adjust(p_cont, method = "BH"), 3),
                                FDR_bin  = signif(p.adjust(p_bin, method = "BH"), 3)
                        ) %>%
                        ungroup()
        }
        
        return(final_df)
}
