# generische Funktionen:
# Pakete laden
library(dplyr)
library(broom.helpers)
library(survival)
library(survminer)
library(stringr)
library(writexl)
library(readxl)
library(Biobase)
library(gtsummary)
library(tidyverse)
library(flextable)
library(viper)
# Funktion run cox: Input: Dataframe, vars = Variablen, adj_vars = adjustierungen (z.B. AJCC)
# bei multivariaten Tests
run_cox <- function(data, vars, adj_vars = NULL) {
        
        results_list <- lapply(vars, function(x) {
                
                # 1. Modell berechnen
                form <- as.formula(paste("surv_obj ~", paste(c(x, adj_vars), collapse = " + ")))
                fit <- tryCatch(coxph(form, data = data), error = function(e) NULL)
                
                # 2. P_Feature (Anova LR-Test) separat berechnen
                p_f <- tryCatch({
                        if(is.null(fit)) { NA } else {
                                res_anova <- car::Anova(fit, test="LR")
                                row_idx <- which(gsub("`", "", rownames(res_anova)) == x)
                                if(length(row_idx) > 0) as.numeric(res_anova[row_idx, "Pr(>Chisq)"]) else NA
                        }
                }, error = function(e) NA)
                
                # 3. Tabelle erstellen
                res <- tryCatch({
                        if(is.null(fit)) {
                                data.frame(variable = x, label = "Modell-Fehler", n_obs = nrow(data))
                        } else {
                                tb <- broom.helpers::tidy_plus_plus(
                                        fit, 
                                        exp = TRUE, 
                                        add_reference_rows = TRUE,
                                        data = data,
                                        tidy_fun = broom.helpers::tidy_parameters
                                )
                                # Sicherstellen, dass wir nur die Hauptvariable x nehmen
                                tb[tb$variable == x, ]
                        }
                }, error = function(e) {
                        data.frame(variable = x, label = "Tidy-Fehler", n_obs = nrow(data))
                })
                
                # 4. Spalten absichern und P_Feature hinzufügen
                needed_cols <- c("estimate", "p.value", "conf.low", "conf.high", "n_obs", "label", "variable")
                for(col in needed_cols) {
                        if(!col %in% names(res)) res[[col]] <- NA
                }
                
                # P_Feature als Spalte anhängen (funktioniert immer, egal wie viele Zeilen res hat)
                res$P_Feature <- p_f
                
                return(res)
        })
        
        # 5. Finales Zusammenführen
        final_df <- dplyr::bind_rows(results_list)
        
        if (nrow(final_df) > 0) {
                final_df <- final_df %>%
                        dplyr::select(any_of(c(
                                Rubrik = "variable", Level = "label", N = "n_obs", 
                                HR = "estimate", "conf.low", "conf.high", 
                                P_Level = "p.value", "P_Feature"
                        ))) %>%
                        # Sortierung nach P-Wert der Variable
                        dplyr::arrange(P_Feature)
        }
        
        return(final_df)
}

cox_uni <- function(data, vars) {
        lapply(vars, function(x) {
                # 1. Modell rechnen
                fit <- coxph(as.formula(paste("Surv_obj ~", x)), data = data)
                
                # 2. Tabelle erstellen
                tb <- broom.helpers::tidy_plus_plus(
                        fit, exp = TRUE, add_reference_rows = TRUE, 
                        data = data, tidy_fun = broom.helpers::tidy_parameters
                )
                
                # 3. P-Wert einfach aus der Spalte p.value nehmen (der erste nicht-NA Wert)
                # Das ersetzt die car::Anova Logik und kann nicht "0 rows" sein.
                p_val <- na.omit(tb$p.value)[1]
                tb$P_Feature <- as.numeric(p_val)
                
                return(tb)
        }) %>% 
                bind_rows() %>%
                dplyr::select(any_of(c(Rubrik="variable", Level="label", N="n_obs", HR="estimate", 
                                       "conf.low", "conf.high", P_Level="p.value", "P_Feature")))
}

cox_multi <- function(data, vars, adjvars = NULL) {
        # 1. Modell rechnen
        all_model_vars <- unique(c(vars, adjvars))
        form <- as.formula(paste("Surv_obj ~", paste(all_model_vars, collapse = " + ")))
        fit <- coxph(form, data = data)
        
        # 2. Tabelle erstellen
        tb <- broom.helpers::tidy_plus_plus(
                fit, exp = TRUE, add_reference_rows = TRUE, 
                data = data, tidy_fun = broom.helpers::tidy_parameters
        )
        
        # 3. P_Feature Logik (Wald-Test P-Werte als Fallback)
        final_tb <- tb %>%
                group_by(variable) %>%
                mutate(P_Feature = min(p.value, na.rm = TRUE)) %>%
                ungroup() %>%
                # Nur Hauptvariablen anzeigen
                filter(variable %in% vars) %>%
                dplyr::select(any_of(c(
                        Rubrik = "variable", Level = "label", N = "n_obs", 
                        HR = "estimate", "conf.low", "conf.high", 
                        P_Level = "p.value", "P_Feature"
                ))) %>%
                # 4. Sortierung nach P_Feature (aufsteigend)
                arrange(P_Feature)
        
        return(final_tb)
}
#----------Function cox_adj iterates for each variable in vars adjusted by adjvars the 
# cox regression summarizes the output in a dataframe
cox_adj <- function(data, vars, adjvars = NULL) {
        
        # Wir loopen über jede einzelne Hauptvariable (v)
        purrr::map_df(vars, function(v) {
                
                # 1. Formel erstellen: Hauptvariable + alle Adjustierungsvariablen
                current_model_vars <- unique(c(v, adjvars))
                form <- as.formula(paste("Surv_obj ~", paste(current_model_vars, collapse = " + ")))
                
                # 2. Modell rechnen
                fit <- tryCatch(
                        coxph(form, data = data),
                        error = function(e) return(NULL) # Falls ein Modell nicht konvergiert
                )
                
                if (is.null(fit)) return(NULL)
                
                # 3. Tabelle erstellen mit broom.helpers
                tb <- broom.helpers::tidy_plus_plus(
                        fit, exp = TRUE, add_reference_rows = TRUE, 
                        data = data, tidy_fun = broom.helpers::tidy_parameters
                )
                
                # 4. Nur die Ergebnisse der aktuellen Hauptvariable (v) behalten
                # Die Adjustierungsvariablen fliegen hier aus der Anzeige, 
                # wurden aber im Hintergrund mitgerechnet.
                res <- tb %>%
                        filter(variable == v) %>%
                        mutate(P_Feature = min(p.value, na.rm = TRUE))
                
                return(res)
                
        }) %>%
                # 5. Finale Formatierung der gesammelten Ergebnisse
                dplyr::select(any_of(c(
                        Rubrik = "variable", Level = "label", N = "n_obs", 
                        HR = "estimate", "conf.low", "conf.high", 
                        P_Level = "p.value", "P_Feature"
                ))) %>%
                arrange(P_Feature)
}

plot_forest2 <- function(df, filter_vars = unique(df$Rubrik), sort_by = "input") {
        
        # 1. Daten filtern
        plot_data <- df %>%
                filter(Rubrik %in% filter_vars)
        
        # 2. Rubriken (Facetten) in der Reihenfolge des Inputs fixieren
        plot_data$Rubrik <- factor(plot_data$Rubrik, levels = unique(plot_data$Rubrik))
        
        # 3. Sortierung der Level
        if (sort_by == "hr") {
                # Sortiere erst den DF, dann nutze die Reihenfolge für die Factor Levels
                plot_data <- plot_data %>%
                        arrange(Rubrik, desc(HR)) %>%
                        mutate(Level_unique = factor(paste0(Rubrik, Level), 
                                                     levels = rev(paste0(Rubrik, Level))))
        } else {
                # Standard-Sortierung (Reihenfolge wie im Input-DF)
                plot_data <- plot_data %>%
                        mutate(Level_unique = factor(paste0(Rubrik, Level), 
                                                     levels = rev(unique(paste0(Rubrik, Level)))))
        }
        
        
        # 4. Labels erstellen (HR, p-Wert und N in einer Zeile)
        plot_data <- plot_data %>%
                mutate(
                        plot_label = ifelse(is.na(conf.low), 
                                            sprintf("Ref. (n=%d)", N), 
                                            sprintf("HR %.2f (p=%.3f, n=%d)", HR, P_Level, N))
                )
        
        # 5. Der Plot
        ggplot(plot_data, aes(x = HR, y = Level)) +
                geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
                geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), 
                               height = 0.2, color = "midnightblue", na.rm = TRUE) +
                # Punkte mit fester Größe (size = 3)
                geom_point(color = "midnightblue", size = 3) +
                # Text-Labels mit integriertem N
                geom_text(aes(label = plot_label), hjust = -0.1, vjust = -0.7, size = 3) +
                facet_grid(Rubrik ~ ., scales = "free_y", space = "free_y") +
                scale_x_log10(expand = expansion(mult = c(0.1, 0.5))) + 
                theme_bw() +
                labs(x = "Hazard Ratio (log scale)", y = "") +
                theme(strip.text.y = element_text(angle = 0), 
                      panel.grid.minor = element_blank(),
                      legend.position = "none") # Legende entfernt, da N im Text steht
}



#-----------Kaplan Meier Plot for various groups------------------------
plot_km <- function(data, zeit, status, group, 
                    title = "Kaplan–Meier-Survival") {
        
        # Prüfen
        if (!all(c(zeit, status, group) %in% names(data))) {
                stop("Eine der angegebenen Spalten existiert nicht im Dataframe.")
        }
        
        # Interne Kopie mit Standardnamen
        df <- data[, c(zeit, status, group)]
        names(df) <- c("time", "status", "group")
        
        # NA entfernen
        df <- df[complete.cases(df), ]
        
        # Zeit als numerisch
        df$time <- suppressWarnings(as.numeric(df$time))
        
        # Status 0/1
        dead_labels <- c("Dead", "dead", "DEAD", "1", 1, TRUE, "TRUE", "1:DECEASED")
        df$status_num <- as.numeric(df$status %in% dead_labels)
        
        # Group als Faktor
        df$group <- factor(df$group)
        
        # KM-Modell (jetzt ganz sauber!)
        fit <- survival::survfit(
                survival::Surv(time, status_num) ~ group,
                data = df
        )
        
        # Farben
        km_colors <- scales::hue_pal()(length(levels(df$group)))
        
        # Plot
        survminer::ggsurvplot(
                fit,
                data       = df,
                pval       = TRUE,
                #risk.table = TRUE,
                #conf.int   = TRUE,
                palette    = km_colors,
                title      = title,
                xlab       = zeit,
                ylab       = "Survival Probability",
                legend.title = "",
                legend.labs = levels(df$group),
                ggtheme    = ggplot2::theme_minimal()
        )
}






library(dplyr)
library(flextable)

create_cox_summary_table <- function(cox_results) {
        # 1. Daten kompakt aufbereiten
        summary_df <- cox_results %>%
                group_by(Feature = Rubrik) %>%
                summarize(
                        N = sum(N, na.rm = TRUE),
                        P_Raw = dplyr::first(P_Feature),
                        HR_Impact = if(n() == 1) sprintf("%.2f (Unit)", dplyr::first(HR)) else {
                                h <- HR[HR != 1 & !is.na(HR)]; if(length(h)==0) "Ref" else sprintf("%.2f-%.2f", min(h), max(h))
                        }
                ) %>%
                arrange(P_Raw) %>%
                transmute(
                        `#` = row_number(), Feature, N, 
                        `HR (Impact)` = HR_Impact, 
                        `P Feature` = format.pval(P_Raw, eps = .001, digits = 3)
                )
        
        # 2. Minimale Flextable
        flextable(summary_df) %>%
                autofit() %>%
                bold(part = "header") %>%
                align(j = c(1, 3, 5), align = "center", part = "all")
}
#######Gerenderte Deteilliste mit HRs und Levels für Word Export
render_cox_table <- function(df, filter_vars = NULL) {
        if (!is.null(filter_vars)) df <- df %>% filter(Rubrik %in% filter_vars)
        
        df %>%
                mutate(
                        HR_CI = ifelse(is.na(conf.low), "1.00 (Ref.)", 
                                       sprintf("%.2f (%.2f - %.2f)", HR, conf.low, conf.high)),
                        # Formatierung p-Werte: kleine Werte als <0.001
                        across(c(P_Level, P_Feature), ~ ifelse(.x < 0.001, "<0.001", sprintf("%.3f", .x)))
                ) %>%
                select(Rubrik, Level, N, HR_CI, P_Level, P_Feature) %>%
                flextable() %>%
                merge_v(j = c("Rubrik", "P_Feature")) %>% 
                set_header_labels(HR_CI = "HR (95% CI)", P_Level = "p (Level)", P_Feature = "p (Feature)") %>%
                theme_vanilla() %>%
                valign(j = c("Rubrik", "P_Feature"), valign = "top") %>% # P-Feature oben ausrichten
                autofit()
}

#######Forest_plots auf Basis der Cox_results###################################
plot_forest <- function(df, filter_vars = unique(df$Rubrik)) {
        
        plot_data <- df %>%
                filter(Rubrik %in% filter_vars) %>%
                # Label für den Text im Plot (nur dort, wo HR nicht 1 ist)
                mutate(
                        plot_label = ifelse(HR == 1, "Ref.", 
                                            sprintf("HR %.2f (p=%.3f)", HR, P_Level))
                )
        
        ggplot(plot_data, aes(x = HR, y = Level)) +
                # Vertikale Linie bei 1
                geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
                # Fehlerbalken (nur für Nicht-Referenzwerte)
                geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2, color = "midnightblue") +
                # Punkte (Größe nach N)
                geom_point(aes(size = N), color = "midnightblue") +
                # HR und P-Wert als Text neben die Punkte schreiben
                geom_text(aes(label = plot_label), hjust = -0.2, vjust = -0.5, size = 3) +
                # Trennung nach Rubrik (Feature)
                facet_grid(Rubrik ~ ., scales = "free_y", space = "free_y") +
                scale_x_log10(expand = expansion(mult = c(0.1, 0.4))) + # Platz für Text rechts
                theme_bw() +
                labs(x = "Hazard Ratio (log scale)", y = "") +
                theme(strip.text.y = element_text(angle = 0), # Feature-Namen horizontal
                      panel.grid.minor = element_blank(),
                      legend.position = "bottom")
}
plot_forest1 <- function(df, filter_vars = unique(df$Rubrik), sort_by = "alphabetical") {
        
        plot_data <- df %>%
                filter(Rubrik %in% filter_vars) %>%
                mutate(
                        plot_label = ifelse(HR == 1, "Ref.", 
                                            sprintf("HR %.2f (p=%.3f)", HR, P_Level))
                )
        
        # --- Sortierlogik ---
        if (sort_by == "hr") {
                # Sortierung innerhalb der Rubrik nach HR (aufsteigend)
                plot_data <- plot_data %>%
                        mutate(Level = reorder(Level, HR))
                
        } else if (sort_by == "alphabetical") {
                # Standard: Alphabetisch (für AJCC oft problematisch, daher hier der Fix für römische Zahlen)
                # Wir kehren es um, damit im Plot (von oben nach unten) I, II, III erscheint
                plot_data <- plot_data %>%
                        mutate(Level = factor(Level, levels = rev(sort(unique(Level)))))
        }
        # --------------------
        
        ggplot(plot_data, aes(x = HR, y = Level)) +
                geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
                geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2, color = "midnightblue") +
                geom_point(aes(size = N), color = "midnightblue") +
                geom_text(aes(label = plot_label), hjust = -0.2, vjust = -0.5, size = 3) +
                facet_grid(Rubrik ~ ., scales = "free_y", space = "free_y") +
                scale_x_log10(expand = expansion(mult = c(0.1, 0.4))) + 
                theme_bw() +
                labs(x = "Hazard Ratio (log scale)", y = "") +
                theme(strip.text.y = element_text(angle = 0), 
                      panel.grid.minor = element_blank(),
                      legend.position = "bottom")
}

plot_forest4 <- function(df, filter_vars = unique(df$Rubrik), sort_by = "input", title = "Forest Plot") {
        
        # 1. Daten filtern & P_Feature in den Rubrik-Namen integrieren
        plot_data <- df %>%
                filter(Rubrik %in% filter_vars) %>%
                mutate(
                        # Erstellt ein Label wie "subtypeTCGA (p=0.026)"
                        Rubrik_P = sprintf("%s\n(p=%.3f)", Rubrik, P_Feature),
                        Rubrik_P = factor(Rubrik_P, levels = unique(Rubrik_P[match(filter_vars, Rubrik)]))
                )
        
        # 2. Sortierung anwenden
        if (sort_by == "hr") {
                plot_data <- plot_data %>%
                        arrange(Rubrik_P, desc(is.na(HR)), HR) 
        }
        
        # 3. Eindeutige ID für die Y-Achse
        plot_data <- plot_data %>%
                mutate(row_id = row_number(),
                       Level_unique = factor(row_id, levels = rev(row_id)))
        
        # 4. Labels für die Zeilen (HR, p_level, n)
        plot_data <- plot_data %>%
                mutate(
                        plot_label = ifelse(is.na(conf.low), 
                                            sprintf("Ref. (n=%d)", N), 
                                            sprintf("%.2f (p=%.3f, n=%d)", HR, P_Level, N))
                )
        
        # 5. Der Plot
        ggplot(plot_data, aes(x = HR, y = Level_unique)) +
                geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
                geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), 
                               height = 0.2, color = "midnightblue", na.rm = TRUE) +
                geom_point(color = "midnightblue", size = 3) +
                geom_text(aes(label = plot_label, x = ifelse(is.na(conf.high), HR, conf.high)), 
                          hjust = -0.1, size = 3, color = "black", na.rm = TRUE) +
                # Hier nutzen wir jetzt die Rubrik mit inkludiertem P-Wert
                facet_grid(Rubrik_P ~ ., scales = "free_y", space = "free_y") +
                scale_x_log10(expand = expansion(mult = c(0.1, 0.5))) + 
                scale_y_discrete(labels = setNames(as.character(plot_data$Level), plot_data$row_id)) +
                theme_bw() +
                labs(title = title, x = "Hazard Ratio (log scale)", y = "") +
                theme(
                        plot.title = element_text(face = "bold", size = 14),
                        strip.text.y = element_text(angle = 0, face = "bold", size = 8), 
                        panel.grid.minor = element_blank(),
                        legend.position = "none"
                ) +
                coord_cartesian(clip = "off")
}


############################Excel Standard Export######################################
library(openxlsx)

export_to_excel <- function(..., file_name = "temp_result.xlsx", suffix = NULL) {
        library(openxlsx)
        
        # 1. Daten fangen (Liste oder Einzelobjekte)
        args <- list(...)
        data_list <- if(length(args) == 1 && is.list(args[[1]])) args[[1]] else {
                setNames(args, sapply(substitute(list(...))[-1], deparse))
        }
        
        # 2. Workbook laden oder neu erstellen
        wb <- if(file.exists(file_name)) loadWorkbook(file_name) else createWorkbook()
        
        # 3. Sheets hinzufügen
        mapply(function(df, nm) {
                # Namen mit Suffix generieren und auf 31 Zeichen kürzen
                full_nm <- substr(make.names(if(!is.null(suffix)) paste0(nm, "_", suffix) else nm), 1, 31)
                
                # Bestehendes Sheet ggf. ersetzen
                if(full_nm %in% names(wb)) removeWorksheet(wb, full_nm)
                addWorksheet(wb, full_nm)
                
                # Daten schreiben (schlichtes Design) und Spaltenbreite anpassen
                writeData(wb, full_nm, df)
                setColWidths(wb, full_nm, cols = 1:ncol(df), widths = "auto")
        }, data_list, names(data_list))
        
        # 4. Nur Speichern
        saveWorkbook(wb, file_name, overwrite = TRUE)
}

##########################Functions for 03 Geneset Analysis#######################
#----------------Gene_Sets for Hallmark enrichment, gene_atlas = Gene Names------
library(msigdbr)
library(org.Hs.eg.db)
m_df <- msigdbr(species = "Homo sapiens", collection = "H")
gene_sets <- split(x = m_df$gene_symbol, f = m_df$gs_name) # for camera algorithm
gene_atlas <- AnnotationDbi::select(org.Hs.eg.db, keys = keys(org.Hs.eg.db, "SYMBOL"), 
                                    columns = "GENENAME", keytype = "SYMBOL")

rm(m_df)
library(tidyverse)
gene_mapping <- enframe(gene_sets, name = "Hallmark", value = "SYMBOL") %>%
        unnest(SYMBOL) %>%  # Macht aus der Liste pro Zeile einzelne Zeilen
        group_by(SYMBOL) %>%
        summarise(Hallmark_Pathways = paste(Hallmark, collapse = ", "), .groups = "drop")%>%
        mutate(Hallmark_Pathways = stringr::str_remove_all(Hallmark_Pathways, "HALLMARK_"))
detach("package:msigdbr", unload = TRUE)
detach("package:org.Hs.eg.db", unload = TRUE)
detach("package:AnnotationDbi", unload = TRUE)
write_rds(gene_atlas, "Data/gene_atlas.rds")
write_rds(gene_mapping, "Data/gene_mapping.rds")
write_rds(gene_sets, "Data/gene_sets.rds")
#-------------------------Limma Differential Analysis-----------------------------

#-------------------------Limma Hallmark Analysis---------------------------------
# this method gives a major category for Camera hallmarks
get_hallmark_category <- function(pathway) {
        pathway <- str_remove(pathway, "^HALLMARK_")
        case_when(
                pathway %in% c("ADIPOGENESIS", "BILE_ACID_METABOLISM", "CHOLESTEROL_HOMEOSTASIS", "FATTY_ACID_METABOLISM", "GLYCOLYSIS", "OXIDATIVE_PHOSPHORYLATION", "XENOBIOTIC_METABOLISM") ~ "Metabolism",
                pathway %in% c("ALLOGRAFT_REJECTION", "COMPLEMENT", "IL2_STAT5_SIGNALING", "IL6_JAK_STAT3_SIGNALING", "INFLAMMATORY_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB") ~ "Immune",
                pathway %in% c("DNA_REPAIR", "G2M_CHECKPOINT", "E2F_TARGETS", "MITOTIC_SPINDLE", "MYC_TARGETS_V1", "MYC_TARGETS_V2", "SPERMATOGENESIS") ~ "Proliferation",
                pathway %in% c("APICAL_JUNCTION", "APICAL_SURFACE", "COAGULATION", "EPITHELIAL_MESENCHYMAL_TRANSITION", "HYPOXIA", "ANGIOGENESIS", "PEROXISOME", "REACTIVE_OXYGEN_SPECIES_PATHWAY", "MTORC1_SIGNALING", "UNFOLDED_PROTEIN_RESPONSE") ~ "Cellular Process",
                pathway %in% c("APOPTOSIS", "HEDGEHOG_SIGNALING", "KRAS_SIGNALING_DN", "KRAS_SIGNALING_UP", "NOTCH_SIGNALING", "P53_PATHWAY", "PI3K_AKT_MTOR_SIGNALING", "PROTEIN_SECRETION", "TGF_BETA_SIGNALING", "WNT_BETA_CATENIN_SIGNALING") ~ "Signaling",
                pathway %in% c("MYOGENESIS", "PANCREAS_BETA_CELLS", "UV_RESPONSE_DN", "UV_RESPONSE_UP", "ESTROGEN_RESPONSE_EARLY", "ESTROGEN_RESPONSE_LATE", "ANDROGEN_RESPONSE") ~ "Development",
                TRUE ~ "Other"
        )
}


#--------------------------------run_DiffLimmaCam--------------------------------
# this method calculates the differential gene analysis with LIMMA and performs
# a hallmark aggregation view using Camera
# contrast matrix is each Level against the avg of the others--------------------
run_DiffLimmaCam <- function(eset, target_var, confounders = c("AGE", "SEX", "AJCC"), gene_sets = gene_sets) {
        library(limma)
        library(tidyverse)
        library(Biobase)
        
        # --- 1. INTERNE REINIGUNG ---
        # Alle benötigten Variablen definieren
        vars_to_keep <- c(target_var, confounders)
        
        # NAs entfernen
        keep_probes <- complete.cases(pData(eset)[, vars_to_keep, drop = FALSE])
        eset_clean <- eset[, keep_probes]
        
        # Whitespaces in Metadaten & Gen-Namen (Rownames) killen
        pData(eset_clean) <- pData(eset_clean) %>% 
                mutate(across(where(is.character), ~ str_trim(gsub("[[:space:]]", " ", .x))))
        rownames(eset_clean) <- str_trim(gsub("[[:space:]]", "", rownames(eset_clean)))
        
        # --- 2. SETUP DESIGN & KONTRASTE ---
        meta <- pData(eset_clean)
        # Zielvariable säubern (z.B. "Stage III" -> "Stage.III")
        meta[[target_var]] <- as.factor(make.names(meta[[target_var]]))
        levels_groups <- levels(meta[[target_var]])
        
        # Design-Matrix ohne Intercept
        formula_str <- as.formula(paste("~ 0 +", target_var, "+", paste(confounders, collapse = " + ")))
        design <- model.matrix(formula_str, data = meta)
        
        # Spaltennamen säubern: Präfix (z.B. "LAUREN") entfernen
        colnames(design) <- str_remove(colnames(design), fixed(target_var))
        colnames(design) <- make.names(colnames(design))
        
        # Automatischer Kontrast: Einer gegen den Durchschnitt der anderen (mit Backticks!)
        contrasts_vec <- sapply(levels_groups, function(lvl) {
                others <- setdiff(levels_groups, lvl)
                if(length(others) == 0) return(NULL)
                paste0("`", lvl, "` - (", paste0("`", others, "`", collapse = " + "), ") / ", length(others))
        })
        names(contrasts_vec) <- levels_groups
        
        # --- 3. FITTING & STATISTIK ---
        fit <- lmFit(exprs(eset_clean), design)
        cont_matrix <- makeContrasts(contrasts = contrasts_vec, levels = design)
        fit2 <- contrasts.fit(fit, cont_matrix) %>% eBayes()
        
        # --- 4. PATHWAY ANALYSE (Classic Camera) ---
        indices <- ids2indices(gene_sets, rownames(eset_clean))
        
        camera_res <- map(colnames(cont_matrix), function(coef) {
                camera(exprs(eset_clean), index = indices, design = design, contrast = cont_matrix[, coef]) %>%
                        rownames_to_column("Pathway")
        })
        names(camera_res) <- colnames(cont_matrix)
        
        # --- 5. GEN-TABELLEN (TopTables) ---
        tt_res <- map(colnames(cont_matrix), function(coef) {
                topTable(fit2, coef = coef, number = Inf)
        })
        names(tt_res) <- colnames(cont_matrix)
        
        # Return alles als Paket
        message(sprintf("Erfolgreich analysiert: %d Proben für Feature '%s'.", ncol(eset_clean), target_var))
        return(list(tables = tt_res, camera = camera_res, fit = fit2, eset = eset_clean))
}

run_DiffLimmaCam1 <- function(eset, target_var, confounders = c("AGE", "SEX", "AJCC"), gene_sets) {
        library(limma)
        library(tidyverse)
        library(Biobase)
        
        # --- 1. INTERNE REINIGUNG ---
        vars_to_keep <- c(target_var, confounders)
        
        # NAs aus den benötigten klinischen Spalten entfernen
        keep_probes <- complete.cases(pData(eset)[, vars_to_keep, drop = FALSE])
        eset_clean <- eset[, keep_probes]
        
        # Whitespaces in Metadaten & Rownames killen
        pData(eset_clean) <- pData(eset_clean) %>% 
                mutate(across(where(is.character), ~ str_trim(gsub("[[:space:]]", " ", .x))))
        rownames(eset_clean) <- str_trim(gsub("[[:space:]]", "", rownames(eset_clean)))
        
        # --- 2. SETUP DESIGN & KONTRASTE ---
        meta <- pData(eset_clean)
        
        # Zielvariable in sauberen Faktor umwandeln
        meta[[target_var]] <- as.factor(make.names(meta[[target_var]]))
        levels_groups <- levels(meta[[target_var]])
        
        if (length(levels_groups) < 2) {
                stop(sprintf("Die Zielvariable '%s' hat nach dem NA-Filter weniger als 2 Stufen!", target_var))
        }
        
        # NEU: Confounder prüfen und filtern (müssen mindestens 2 unterschiedliche Werte haben)
        valid_confounders <- c()
        for (conf in confounders) {
                # In Faktor umwandeln, um eindeutige Levels zu zählen
                clean_vals <- as.factor(make.names(meta[[conf]]))
                
                if (nlevels(clean_vals) >= 2) {
                        meta[[conf]] <- clean_vals
                        valid_confounders <- c(valid_confounders, conf)
                } else {
                        message(sprintf("Hinweis: Confounder '%s' wurde entfernt, da er nur 1 Level besitzt.", conf))
                }
        }
        
        # Design-Matrix dynamisch bauen (nur mit gültigen Confoundern)
        if (length(valid_confounders) > 0) {
                formula_str <- as.formula(paste("~ 0 +", target_var, "+", paste(valid_confounders, collapse = " + ")))
        } else {
                formula_str <- as.formula(paste("~ 0 +", target_var))
        }
        
        design <- model.matrix(formula_str, data = meta)
        
        # Spaltennamen des Designs säubern
        colnames(design) <- gsub(paste0("^", target_var), "", colnames(design))
        colnames(design) <- make.names(colnames(design))
        
        # Automatischer Kontrast: Einer gegen den Durchschnitt der anderen
        contrasts_vec <- sapply(levels_groups, function(lvl) {
                others <- setdiff(levels_groups, lvl)
                if(length(others) == 0) return(NULL)
                paste0(lvl, " - (", paste0(others, collapse = " + "), ") / ", length(others))
        })
        names(contrasts_vec) <- levels_groups
        
        # --- 3. FITTING & STATISTIK ---
        fit <- lmFit(exprs(eset_clean), design)
        
        unquoted_contrasts <- lapply(contrasts_vec, function(x) parse(text = x)[])
        cont_matrix <- do.call(makeContrasts, c(unquoted_contrasts, list(levels = design)))
        
        fit2 <- contrasts.fit(fit, cont_matrix) %>% eBayes()
        
        # --- 4. PATHWAY ANALYSE (Classic Camera) ---
        indices <- ids2indices(gene_sets, rownames(eset_clean))
        
        camera_res <- map(colnames(cont_matrix), function(coef) {
                camera(exprs(eset_clean), index = indices, design = design, contrast = cont_matrix[, coef]) %>%
                        rownames_to_column("Pathway")
        })
        names(camera_res) <- colnames(cont_matrix)
        
        # --- 5. GEN-TABELLEN (TopTables) ---
        tt_res <- map(colnames(cont_matrix), function(coef) {
                topTable(fit2, coef = coef, number = Inf)
        })
        names(tt_res) <- colnames(cont_matrix)
        
        message(sprintf("Erfolgreich analysiert: %d Proben für Feature '%s'.", ncol(eset_clean), target_var))
        return(list(tables = tt_res, camera = camera_res, fit = fit2, eset = eset_clean))
}




#--------------------------------- Plot Camera----------------------------------
# this function plots the camera result of the previous run_DiffLimmaCam--------
plot_camera_comparison <- function(cam_list, indices = 1:length(cam_list), plot_title = "Hallmark enrichment analysis") {
        sel <- cam_list[indices]
        
        df <- imap_dfr(sel, ~ .x %>% 
                               mutate(Comparison = .y, 
                                      Pathway = str_remove(Pathway, "^HALLMARK_"),
                                      Stat = ifelse(Direction == "Up", -log10(FDR), -(-log10(FDR))))) %>%
                filter(FDR <= 0.05) %>%
                mutate(Category = get_hallmark_category(Pathway)) %>%
                # Alphabetische Sortierung (A oben)
                mutate(Pathway = factor(Pathway, levels = rev(sort(unique(Pathway)))))
        
        ggplot(df, aes(x=Stat, y=Pathway, fill=Direction)) + 
                geom_col() +
                facet_grid(Category ~ Comparison, scales="free_y", space="free_y") +
                scale_fill_manual(values=c("Down"="#377eb8", "Up"="#e41a1c")) +
                theme_bw() + 
                labs(
                        title = plot_title,
                        x = "-log10(FDR) * Direction", 
                        y = NULL
                ) +
                theme(
                        strip.text.y = element_text(angle = 0),
                        plot.title = element_text(face = "bold", size = 14)
                )
}

#----enrichtment of limma tables with gene stem data----------------------------
enrich_limma_tables <- function(tables_list, gene_atlas, pathway_mapping) {
        purrr::map(tables_list, function(df) {
                df %>%
                        as.data.frame() %>%
                        mutate(SYMBOL = rownames(.)) %>%
                        
                        # 1. Gene Atlas
                        left_join(gene_atlas, by = "SYMBOL") %>%
                        
                        # 2. Pathway Mapping
                        left_join(pathway_mapping, by = "SYMBOL") %>%
                        
                        # 3. Aufbereitung & Sortierung
                        mutate(Rank = row_number()) %>%
                        dplyr::select(
                                Rank, 
                                SYMBOL, 
                                any_of("GENENAME"), 
                                everything(), 
                                any_of("Hallmark_Pathways")
                        )
        })
}


#---------------------------------gene-Cox Regression---------------------------
run_gene_cox <- function(gene_expression, surv_data, time_col, event_col, confounders) {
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

#--------Run Cox analysis------Übergebe dset, bekomme z-statistik aus cox-Regression
#--------Run Cox analysis------Übergebe dset, bekomme z-statistik aus cox-Regression
run_cox_analysis <- function(dset, confounders, time_col = "OS_MONTHS", event_col = "OS_STATUS") {
        library(dplyr)
        library(survival)
        
        # --- FIX 1: Metadaten aus ExpressionSet extrahieren und bereinigen ---
        meta <- pData(dset)
        
        # Zeit-Spalte numerisch machen
        meta[[time_col]] <- as.numeric(as.character(meta[[time_col]]))
        
        # Status-Spalte bereinigen (fängt Text ab wie "1:DECEASED" oder "0:LIVING")
        status_raw <- as.character(meta[[event_col]])
        if (any(grepl(":", status_raw))) {
                # Falls TCGA-Format (z.B. "1:DECEASED"), extrahiere die Zahl vor dem Doppelpunkt
                meta[[event_col]] <- as.numeric(sub(":.*", "", status_raw))
        } else {
                # Falls es reiner Text oder bereits Zahlen als Text sind
                meta[[event_col]] <- as.numeric(status_raw)
        }
        
        # Zurückschreiben ins ExpressionSet
        pData(dset) <- meta
        # ---------------------------------------------------------------------
        
        # 1. Cox-Modelle zeilenweise berechnen (Läuft jetzt fehlerfrei durch!)
        cox_results <- t(apply(
                exprs(dset), 
                1, 
                run_gene_cox, 
                surv_data = pData(dset),
                time_col = time_col,
                event_col = event_col,
                confounders = confounders
        ))
        
        # 2. In Data.Frame umwandeln und P-Werte anpassen
        cox_results_df <- as.data.frame(cox_results) %>%
                mutate(adj.P.Val = p.adjust(P, method = "BH")) %>%
                arrange(adj.P.Val)
        
        # 3. Benannten Z-Score-Vektor extrahieren
        z_scores <- cox_results_df$Z
        names(z_scores) <- rownames(cox_results_df)
        
        # 4. Ergebnisse als Liste zurückgeben
        return(list(
                results_table = cox_results_df,
                z_scores = z_scores
        ))
}





#-------------------Plot MS Viper Results Heatmap------------------------------
#
plot_msviper_normalized_heatmap <- function(comp_table_norm, top_n = 50) {
        library(pheatmap)
        library(dplyr)
        library(tidyr)
        
        # 1. Auswahl der Top N Regulatoren basierend auf der höchsten Varianz/Stärke über alle Spalten
        # Da die Daten bereits genormt sind, suchen wir die 'aktivsten' Profile
        plot_data <- comp_table_norm %>%
                rowwise() %>%
                mutate(
                        # Wir ranken nach dem maximalen absoluten (genormten) Wert
                        abs_max_val = max(abs(c_across(starts_with("NES_"))), na.rm = TRUE),
                        top_subtype = names(dplyr::select(., starts_with("NES_")))[which.max(c_across(starts_with("NES_")))]
                ) %>%
                ungroup() %>%
                arrange(desc(abs_max_val)) %>%
                head(top_n) %>%
                # Sortierung für die optische Gruppierung in der Heatmap
                arrange(top_subtype, desc(abs_max_val))
        
        # 2. Matrix extrahieren
        hm_matrix <- plot_data %>% 
                dplyr::select(starts_with("NES_")) %>% 
                as.matrix()
        
        # 3. Rownames setzen
        if("GENENAME" %in% colnames(plot_data)) {
                rownames(hm_matrix) <- paste0(plot_data$SYMBOL, " (", plot_data$GENENAME, ")")
        } else {
                rownames(hm_matrix) <- plot_data$SYMBOL
        }
        
        colnames(hm_matrix) <- gsub("NES_", "", colnames(hm_matrix))
        
        # 4. Gaps für die Gruppierung
        row_gaps <- which(!duplicated(plot_data$top_subtype))[-1] - 1
        
        # 5. Heatmap plotten mit symmetrischer Skala für genormte Werte
        # Wir setzen die Grenzen auf -3 bis 3 (Standardabweichungen)
        pheatmap(hm_matrix, 
                 main = paste("Top", top_n, "Master Regulators (Genormte Aktivität)"),
                 color = colorRampPalette(c("royalblue4", "white", "firebrick3"))(100),
                 # Symmetrische Breaks sorgen dafür, dass weiß exakt bei 0 liegt
                 breaks = seq(-3, 3, length.out = 101), 
                 cluster_rows = FALSE, 
                 cluster_cols = TRUE, 
                 border_color = "white",
                 fontsize_row = 8,
                 gaps_row = row_gaps,
                 legend_labels = "Z-Score (rel. Aktivität)",
                 angle_col = 45)
}


#--------------------Plot PCA---------------------------------------------------
plot_cohort_mds <- function(dset, var_name, legend_pos = "topright") {
        library(limma)
        
        # 1. Daten extrahieren
        groups <- as.factor(pData(dset)[[var_name]])
        c_name <- deparse(substitute(dset)) |> sub("dset", "", x = _)
        
        # 2. Koordinaten berechnen (ohne zu plotten)
        coord <- plotMDS(exprs(dset), gene.selection = "common", plot = FALSE)
        
        # 3. Plot mit 15% Puffer (f - 0.15) links und rechts zeichnen
        plotMDS(
                coord, 
                col = as.numeric(groups), 
                pch = 19, 
                labels = NULL,
                xlim = extendrange(coord$x, f = 0.15),
                main = paste(c_name, "- MDS Plot")
        )
        
        # 4. Flexible Legende
        legend(legend_pos, legend = levels(groups), col = 1:nlevels(groups), 
               pch = 19, cex = 0.8, bty = "o", bg = "white")
}


#-------------------------------- combine msVIPER results-----------------------
combine_msviper_stouffer_strict <- function(viper_list, sample_sizes, 
                                            fdr_cutoff = 0.05, min_cohorts = 4) {
        # 1. Gemeinsame Master Regulatoren finden
        common_mrs <- Reduce(intersect, lapply(viper_list, function(x) names(x$es$nes)))
        
        if(length(common_mrs) == 0) stop("Keine gemeinsamen Master Regulatoren gefunden!")
        
        # 2. NES extrahieren
        nes_mat <- sapply(viper_list, function(x) x$es$nes[common_mrs])
        rownames(nes_mat) <- common_mrs
        
        # 3. FDRs für jede Kohorte sicher aus den p-Werten berechnen
        # Das verhindert den "ohne Dimensionen"-Fehler komplett
        fdr_list <- lapply(viper_list, function(x) {
                p_vals <- x$es$p.value[common_mrs]
                p.adjust(p_vals, method = "BH")
        })
        fdr_mat <- do.call(cbind, fdr_list)
        rownames(fdr_mat) <- common_mrs
        colnames(fdr_mat) <- names(viper_list)
        
        # 4. Stouffer NES berechnen (mit normierten Gewichten)
        weights <- sqrt(sample_sizes) / sum(sqrt(sample_sizes))
        stouffer_nes <- as.vector(nes_mat %*% weights)
        
        # 5. Konsistenz-Check: In wie vielen Kohorten ist die berechnete FDR signifikant?
        signif_count <- rowSums(fdr_mat < fdr_cutoff, na.rm = TRUE)
        
        # 6. Meta-p und Meta-FDR berechnen
        meta_p <- 2 * pnorm(abs(stouffer_nes), lower.tail = FALSE)
        meta_fdr <- p.adjust(meta_p, method = "BH")
        
        # 7. Finale Tabelle bauen
        result_df <- data.frame(
                MR = common_mrs,
                nes_mat,
                Stouffer_NES = stouffer_nes,
                Meta_FDR = meta_fdr,
                Signif_in_Kohorten = signif_count
        )
        
        # Konsistenz-Filter anwenden
        result_df <- subset(result_df, Signif_in_Kohorten >= min_cohorts)
        
        # Sortieren nach Effektstärke
        result_df <- result_df[order(abs(result_df$Stouffer_NES), decreasing = TRUE), ]
        rownames(result_df) <- NULL
        
        return(result_df)
}
# Variante der Funktion
combine_msviper_stouffer_compact <- function(msSubtypeList, cohort_sizes, min_cohorts = 3) {
        cohort_names <- names(msSubtypeList)
        
        # Extrahiere NES und echte P-Werte direkt aus dem $es Slot
        nes_list <- lapply(msSubtypeList, function(x) x$es$nes)
        pval_list <- lapply(msSubtypeList, function(x) x$es$p.value)
        all_mrs <- unique(unlist(lapply(nes_list, names)))
        
        nes_mat <- sapply(nes_list, function(x) x[all_mrs])
        p_mat   <- sapply(pval_list, function(x) x[all_mrs])
        rownames(nes_mat) <- rownames(p_mat) <- all_mrs
        
        # Gewichte relativieren (Summe = 1), um NES im gleichen Wertebereich zu halten
        w_rel <- cohort_sizes[cohort_names] / sum(cohort_sizes[cohort_names])
        
        valid <- rowSums(!is.na(nes_mat)) >= min_cohorts
        
        meta_res <- t(apply(cbind(nes_mat, p_mat)[valid, , drop=FALSE], 1, function(row) {
                nes <- row[1:length(cohort_names)]
                p   <- row[(length(cohort_names)+1):(2*length(cohort_names))]
                idx <- which(!is.na(nes))
                
                # 1. Kombinierter NES als gewichteter Mittelwert (bleibt im Bereich von -3 bis +3)
                w_curr <- w_rel[idx] / sum(w_rel[idx])
                comb_nes <- sum(nes[idx] * w_curr)
                
                # 2. Meta-P über direktes Kombinieren der Wahrscheinlichkeiten (Fisher-basiert)
                # Verhindert identische FDR-Stufen bei numerischen Limits
                p_clean <- p[idx]
                p_clean[p_clean == 0] <- 1e-16 # Verhindert log(0) Fehler
                chisq_stat <- -2 * sum(log(p_clean))
                meta_p <- pchisq(chisq_stat, df = 2 * length(idx), lower.tail = FALSE)
                
                return(c(Stouffer_NES = comb_nes, Meta_P = meta_p))
        }))
        
        final_df <- data.frame(MR = rownames(meta_res), stringsAsFactors = FALSE)
        
        # Einzelne Kohorten befüllen
        for(cn in cohort_names) {
                final_df[[paste0(cn, "_NES")]] <- nes_mat[final_df$MR, cn]
                # Kohorten-FDR wird hier über die gesamte Matrix berechnet, nicht zeilenweise
                final_df[[paste0(cn, "_FDR")]] <- p.adjust(p_mat[, cn], method = "BH")[final_df$MR]
        }
        
        final_df$Stouffer_NES <- meta_res[, "Stouffer_NES"]
        final_df$Meta_FDR     <- p.adjust(meta_res[, "Meta_P"], method = "BH")
        
        return(final_df[order(final_df$Meta_FDR), ])
}
#---------------------------------Combine MS Viper Results / Meta analysis------
# This function combines multiple msVIPER results using Stouffer's method, ensuring 
# that the combined NES remains within the range of individual studies and that 
#the meta-p-value is calculated correctly. It also filters for master regulators 
# that are significant in at least a minimum number of cohorts.
# the fdr_cutoff is the third smallest fdr value of the cohorts, if there are more than 3 cohorts, otherwise it is the second smallest fdr value
combine_msviper_stouffer_final <- function(msSubtypeList, cohort_sizes, min_cohorts = 3) {
        cohort_names <- names(msSubtypeList)
        w <- sqrt(cohort_sizes[cohort_names])
        
        all_mrs <- unique(unlist(lapply(msSubtypeList, function(x) names(x$es$nes))))
        nes_mat <- sapply(msSubtypeList, function(x) x$es$nes[all_mrs])
        p_mat   <- sapply(msSubtypeList, function(x) x$es$p.value[all_mrs])
        rownames(nes_mat) <- rownames(p_mat) <- all_mrs
        
        valid_mrs <- all_mrs[rowSums(!is.na(nes_mat)) >= min_cohorts]
        
        meta_res <- t(sapply(valid_mrs, function(mr) {
                idx <- which(!is.na(nes_mat[mr, ]))
                curr_n <- nes_mat[mr, idx]; curr_p <- p_mat[mr, idx]; curr_w <- w[idx]
                
                comb_nes <- sum(curr_n * (curr_w^2)) / sum(curr_w^2)
                curr_p[curr_p == 0] <- 1e-16
                z_scores <- qnorm(1 - curr_p / 2) * sign(curr_n)
                meta_p <- 2 * (1 - pnorm(abs(sum(z_scores * curr_w) / sqrt(sum(curr_w^2)))))
                
                return(c(Stouffer_NES = comb_nes, Meta_P = meta_p))
        }))
        
        final_df <- data.frame(MR = valid_mrs, stringsAsFactors = FALSE)
        
        # Einzelkohorten befüllen und FDR-Matrix für den Cutoff vorbereiten
        fdr_mat_valid <- matrix(NA, nrow = length(valid_mrs), ncol = length(cohort_names), dimnames = list(valid_mrs, cohort_names))
        for(cn in cohort_names) {
                final_df[[paste0(cn, "_NES")]] <- nes_mat[valid_mrs, cn]
                adj_p <- p.adjust(p_mat[, cn], method = "BH")[valid_mrs]
                final_df[[paste0(cn, "_FDR")]] <- adj_p
                fdr_mat_valid[, cn] <- adj_p
        }
        
        # Gekoppelte FDR-Berechnung: Holt exakt das Element an der Position 'min_cohorts'
        final_df$FDR_at_cutoff <- apply(fdr_mat_valid, 1, function(row) {
                sorted <- unname(sort(row, na.last = NA))
                if(length(sorted) >= min_cohorts) sorted[min_cohorts] else NA_real_
        })
        
        final_df$Stouffer_NES <- meta_res[, "Stouffer_NES"]
        final_df$Meta_FDR     <- p.adjust(meta_res[, "Meta_P"], method = "BH")
        
        return(final_df[order(final_df$Meta_FDR), ])
}

# calculate meta score for 2 tables of NES with different dimensions, based on the Stouffer NES and FDR at cutoff

calculate_meta_score <- function(table1, table2, name1 = "GS", name2 = "Survival", fdr_cutoff = 0.05) {
        library(dplyr)
        
        # Interne Filterung basierend auf der vorbereiteten Spalte
        t1_prep <- table1 %>%
                filter(!is.na(FDR_at_cutoff) & FDR_at_cutoff < fdr_cutoff) %>%
                select(MR, !!paste0("NES_", name1) := Stouffer_NES, !!paste0("FDR_Cutoff_", name1) := FDR_at_cutoff, !!paste0("Meta_FDR_", name1) := Meta_FDR)
        
        t2_prep <- table2 %>%
                filter(!is.na(FDR_at_cutoff) & FDR_at_cutoff < fdr_cutoff) %>%
                select(MR, !!paste0("NES_", name2) := Stouffer_NES, !!paste0("FDR_Cutoff_", name2) := FDR_at_cutoff, !!paste0("Meta_FDR_", name2) := Meta_FDR)
        
        # Join und ITS (Score) Ermittlung
        t1_prep %>%
                inner_join(t2_prep, by = "MR") %>%
                mutate(Score = .data[[paste0("NES_", name1)]] * .data[[paste0("NES_", name2)]]) %>%
                arrange(desc(Score))
}
# Plot the meta score results as a scatter plot with NES values on x and y axes, colored by Score
plot_meta_scatter  <- function(score_table, top_n = 10) {
        library(ggplot2); library(ggrepel); library(dplyr)
        
        # Holt automatisch die Namen nach dem Präfix "NES_" (z. B. "GS" und "Survival")
        nes_cols <- grep("^NES_", colnames(score_table), value = TRUE)
        name_x <- sub("^NES_", "", nes_cols[1])
        name_y <- sub("^NES_", "", nes_cols[2])
        
        # Daten vereinheitlichen
        df <- score_table %>% 
                mutate(X = .data[[nes_cols[1]]], Y = .data[[nes_cols[2]]], ITS = Score)
        
        # Top-Kandidaten extrahieren
        labels <- bind_rows(
                df %>% filter(X > 0, Y > 0) %>% slice_max(ITS, n = top_n, with_ties = FALSE),
                df %>% filter(X < 0, Y < 0) %>% slice_max(ITS, n = top_n, with_ties = FALSE)
        )
        
        # Plot generieren
        ggplot(df, aes(X, Y)) +
                geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
                geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
                geom_point(aes(color = ITS), alpha = 0.6, size = 2.5) +
                scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
                geom_text_repel(data = labels, aes(label = MR), size = 4, fontface = "bold", box.padding = 0.5) +
                labs(
                        title = paste("Master Regulator Alignment:", name_x, "vs.", name_y),
                        subtitle = paste("Top", top_n, "risk genes (top right) and protectors (bottom left) labeled"),
                        x = paste("Stouffer NES (", name_x, ")"), y = paste("Stouffer NES (", name_y, ")"), color = "ITS"
                ) +
                theme_minimal(base_size = 14) + 
                theme(plot.title = element_text(face = "bold", hjust = 0.5), plot.subtitle = element_text(size = 11, color = "gray30", hjust = 0.5))
}
plot_meta_scatter_4q <- function(score_table, top_n = 5) {
        library(ggplot2); library(ggrepel); library(dplyr)
        
        # 1. Spalten auslesen, Daten vereinheitlichen und ITS definieren
        nes_cols <- grep("^NES_", colnames(score_table), value = TRUE)
        df <- score_table %>% 
                mutate(X = .data[[nes_cols[1]]], Y = .data[[nes_cols[2]]], ITS = Score)
        
        # 2. Über Vorzeichen-Gruppierung (sign) alle 4 Quadranten parallel filtern
        labels <- df %>%
                group_by(Quadrant = paste(sign(X), sign(Y))) %>%
                slice_max(abs(ITS), n = top_n, with_ties = FALSE) %>%
                ungroup()
        
        # 3. Plot generieren und direkt zurückgeben
        ggplot(df, aes(X, Y)) +
                geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
                geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
                geom_point(aes(color = ITS), alpha = 0.6, size = 2.5) +
                scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
                geom_text_repel(data = labels, aes(label = MR), size = 4, fontface = "bold", box.padding = 0.5) +
                labs(
                        title = paste("Master Regulator Alignment:", sub("^NES_", "", nes_cols[1]), "vs.", sub("^NES_", "", nes_cols[2])),
                        subtitle = paste("Top", top_n, "master regulators labeled per quadrant"),
                        x = paste("Stouffer NES (", sub("^NES_", "", nes_cols[1]), ")"), y = paste("Stouffer NES (", sub("^NES_", "", nes_cols[2]), ")"), color = "ITS"
                ) +
                theme_minimal(base_size = 14) + theme(plot.title = element_text(face = "bold", hjust = 0.5), plot.subtitle = element_text(size = 11, color = "gray30", hjust = 0.5))
}




#----------------Compare msViper_results----------------------------------------
compare_msviper_results_complete <- function(msviper_list) {
        library(dplyr)
        library(purrr)
        library(tidyr)
        
        # 1. NES, FDR und Size aus der Liste extrahieren
        df_list <- lapply(names(msviper_list), function(st) {
                res <- msviper_list[[st]]
                data.frame(
                        SYMBOL = names(res$es$nes),
                        NES    = as.numeric(res$es$nes),
                        FDR    = p.adjust(as.numeric(res$es$p.value), method = "BH"),
                        Size   = as.numeric(res$es$size)
                ) %>%
                        rename_with(~ paste0(., "_", st), -SYMBOL)
        })
        
        # 2. Alle Signaturen über das Gen-Symbol mergen (Behält ALLE Gene)
        master_comparison <- purrr::reduce(df_list, full_join, by = "SYMBOL")
        
        # 3. Size-Spalten zu einer einzigen Spalte zusammenfassen
        master_comparison <- master_comparison %>%
                mutate(Size = rowMeans(dplyr::select(., starts_with("Size_")), na.rm = TRUE)) %>%
                dplyr::select(SYMBOL, Size, everything()) %>%
                dplyr::select(-starts_with("Size_"))
        
        # 4. Berechnung von Max_FDR und Max_Abs_NES (Ohne Filterung)
        top_table <- master_comparison %>%
                rowwise() %>%
                # Schlechtester FDR-Wert über die Gruppen hinweg
                mutate(Max_FDR = max(c_across(starts_with("FDR_")), na.rm = TRUE)) %>%
                # Stärkster absoluter NES-Wert über die Gruppen hinweg
                mutate(Max_Abs_NES = max(abs(c_across(starts_with("NES_"))), na.rm = TRUE)) %>%
                ungroup()
        
        # 5. Ranking pro Kategorie nach höchstem NES einfügen
        for (st in names(msviper_list)) {
                nes_col <- paste0("NES_", st)
                rank_col <- paste0("Rank_", st)
                
                top_table <- top_table %>%
                        dplyr::mutate(!!rank_col := min_rank(dplyr::desc(!!sym(nes_col))))
        }
        
        # 6. Mittelwert des Rankings berechnen und danach sortieren
        top_table <- top_table %>%
                rowwise() %>%
                mutate(Mean_Rank = mean(c_across(starts_with("Rank_")), na.rm = TRUE)) %>%
                ungroup() %>%
                # Sortierung aufsteigend nach dem Mean_Rank (bester Rang = kleinste Zahl oben)
                dplyr::arrange(Mean_Rank) %>%
                # Strukturierte Spaltenreihenfolge für die Übersicht
                dplyr::select(SYMBOL, Size, Max_FDR, Max_Abs_NES, everything())
        
        return(top_table)
}













