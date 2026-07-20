library(dplyr)
library(purrr)
#----------------Hallmark / Gen-Stammdaten--------------------------------
# 1. Die Liste in einen Dataframe umwandeln
gene_sets$HALLMARK_ADIPOGENESIS
library(dplyr)
library(tidyr)

hallmarks_flat <- enframe(gene_sets, name = "gs_name", value = "SYMBOL") %>%
        unnest(SYMBOL) %>%
        group_by(SYMBOL) %>%
        summarise(HALLMARKS = paste(gs_name, collapse = "; "), .groups = "drop")

# ms Viper TCGA
subtypes <- levels(dsetT$subtypeTCGA)
msVIPER_TCGA_TCGA <- lapply(subtypes, function(st) {
        # Kontrollgruppe: Alle Subtypen außer dem aktuellen
        others <- setdiff(subtypes, st)
        # Signatur berechnen
        sig <- rowTtest(dsetT, "subtypeTCGA", st, others)
        print(others)
        sig_vector <- (qnorm(sig$p.value/2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
        # Nullmodell berechnen (hier mit 1000 Iterationen für besseren FDR)
        nm <- ttestNull(dsetT, "subtypeTCGA", st, others, per = 1000)
        # msVIPER Lauf
        ms <- msviper(sig_vector, regT, nm)
        return(ms)
})
names(msVIPER_TCGA_TCGA) <- subtypes


#---------------msViper TCGA Typen auf ACRG Datensatz---------------------------
subtypes <- levels(dsetA$subtypeTCGA)
msVIPER_ACRG_TCGA <- lapply(subtypes, function(st) {
        # Kontrollgruppe: Alle Subtypen außer dem aktuellen
        others <- setdiff(subtypes, st)
        # Signatur berechnen
        sig <- rowTtest(dsetA, "subtypeTCGA", st, others)
        sig_vector <- (qnorm(sig$p.value/2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
        # Nullmodell berechnen (hier mit 1000 Iterationen für besseren FDR)
        nm <- ttestNull(dsetA, "subtypeTCGA", st, others, per = 1000)
        # msVIPER Lauf
        ms <- msviper(sig_vector, regA, nm)
        return(ms)
})
names(msVIPER_ACRG_TCGA) <- subtypes

#-----------------ACRG Subtypen auf ACRG Datensatz------------------------------
subtypes <- levels(dsetA$subtypeACRG)
msVIPER_ACRG_ACRG <- lapply(subtypes, function(st) {
        # Kontrollgruppe: Alle Subtypen außer dem aktuellen
        others <- setdiff(subtypes, st)
        print(others)
        # Signatur berechnen
        sig <- rowTtest(dsetA, "subtypeACRG", st, others)
        sig_vector <- (qnorm(sig$p.value/2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
        # Nullmodell berechnen (hier mit 1000 Iterationen für besseren FDR)
        nm <- ttestNull(dsetA, "subtypeACRG", st, others, per = 1000)
        # msVIPER Lauf
        ms <- msviper(sig_vector, regA, nm)
        return(ms)
})
names(msVIPER_ACRG_ACRG) <- subtypes
#------------ACRG Typen auf TCGA Datensatz--------------------------------------
subtypes <- levels(dsetT$subtypeACRG)

msVIPER_TCGA_ACRG <- lapply(subtypes, function(st) {
        # Kontrollgruppe: Alle Subtypen außer dem aktuellen
        others <- setdiff(subtypes, st)
        print(others)
        # Signatur berechnen
        sig <- rowTtest(dsetT, "subtypeACRG", st, others)
        sig_vector <- (qnorm(sig$p.value/2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
        # Nullmodell berechnen (hier mit 1000 Iterationen für besseren FDR)
        nm <- ttestNull(dsetT, "subtypeACRG", st, others, per = 1000)
        # msVIPER Lauf
        ms <- msviper(sig_vector, regT, nm)
        return(ms)
})
names(msVIPER_TCGA_ACRG) <- subtypes

save(msVIPER_TCGA_TCGA, msVIPER_ACRG_TCGA, msVIPER_ACRG_ACRG, msVIPER_TCGA_ACRG, 
     file = "msVIPER_full_objects.RData")
#----------------ACRG Cancer vs. control----------------------------------------
table(dsetA$sample_type)
sigACRG_CAvsControl <- rowTtest(dsetA, "sample_type", "Tumor", "Normal")
sigACRG_CAvsControl <- (qnorm(sigACRG_CAvsControl$p.value/2, lower.tail = FALSE) * 
                                  sign(sigACRG_CAvsControl$statistic))[, 1]
# Nullmodell (Permutationen)
nmACRG_CAvsControl  <- ttestNull(dsetA, "sample_type", "Tumor", "Normal", per = 1000)
# msVIPER Analyse
msACRG_CAvsControl  <- msviper(sigACRG_CAvsControl, regA, nmACRG_CAvsControl)
#-----------------------ACRG Lauren---------------------------------------------
# Signatur berechnen: Lauren diffuse vs. others
sigACRG_diffuse <- rowTtest(dsetA, "lauren", "diffuse", c("intestinal", "mixed", "NOS"))
sigACRG_diffuse <- (qnorm(sigACRG_diffuse$p.value/2, lower.tail = FALSE) * sign(sigACRG_diffuse$statistic))[, 1]
# Nullmodell (Permutationen)
nmACRG_diffuse  <- ttestNull(dsetA, "lauren", "diffuse", c("intestinal", "mixed", "NOS"), per = 1000)
# msVIPER Analyse
msACRG_diffuse  <- msviper(sigACRG_diffuse, regA, nmACRG_diffuse)
masterReg_ACRG_diffuse <- get_top_regulators_extended(msACRG_diffuse, m_t2g, gene_atlas, n_top = 100)
summary(msACRG_diffuse)

View(masterReg_ACRG_diffuse)
# zur Liste hinzufügen: 
msVIPER_ACRG_ACRG[["diffuse"]] <- msACRG_diffuse

#---------------Lauren Diffuse vs. Gesund---------------------------------------
# 1. Signatur berechnen: Diffuse vs. NA
sigACRG_diffuse_vs_NA <- rowTtest(dsetA, "lauren", "diffuse", NA)
sigACRG_diffuse_vs_NA <- (qnorm(sigACRG_diffuse_vs_NA$p.value/2, lower.tail = FALSE) * 
                                    sign(sigACRG_diffuse_vs_NA$statistic))[, 1]

# 2. Nullmodell (Permutationen) explizit gegen NA
nmACRG_diffuse_vs_NA <- ttestNull(dsetA, "lauren", "diffuse", NA, per = 1000)

# 3. msVIPER Analyse
msACRG_diffuse_vs_NA <- msviper(sigACRG_diffuse_vs_NA, regA, nmACRG_diffuse_vs_NA)

# 4. Top Regulatoren & Zusammenfassung
masterReg_diffuse_vs_NA <- get_top_regulators_extended(msACRG_diffuse_vs_NA, m_t2g, gene_atlas, n_top = 100)
summary(msACRG_diffuse_vs_NA)


#--------------------globales NUllmodell (Effizienz)------------------------



#----------------------------analysis-------------------------------------------
msVIPER_ACRG_TCGA_comparison <- compare_msviper_results(
        msVIPER_ACRG_TCGA, m_t2g, gene_atlas, min_nes = 2, fdr_cutoff = 1)


msVIPER_TCGA_TCGA_comparison <- compare_msviper_results(
        msVIPER_TCGA_TCGA, m_t2g, gene_atlas, min_nes = 2, fdr_cutoff = 1)

msVIPER_ACRG_ACRG_comparison <- compare_msviper_results(
        msVIPER_ACRG_ACRG, m_t2g, gene_atlas, min_nes = 2, fdr_cutoff = 1)

msVIPER_TCGA_ACRG_comparison <- compare_msviper_results(
                msVIPER_TCGA_ACRG, m_t2g, gene_atlas, min_nes = 2, fdr_cutoff = 1)
plot_msviper_grouped_heatmap(msVIPER_ACRG_ACRG_comparison)

ms_viper_complist <- list(
        "GS"      = msVIPER_ACRG_TCGA$GS, 
        "EMT"     = msVIPER_ACRG_ACRG$EMT,
        "diffuse" = msACRG_diffuse)

diff_EMT_GS_comp <- compare_msviper_results(ms_viper_complist, 
                                            m_t2g, gene_atlas, min_nes = 2, fdr_cutoff = 1)
plot_msviper_grouped_heatmap(diff_EMT_GS_comp)

plot_msviper_grouped_heatmap(msVIPER_TCGA_TCGA_comparison)
plot_msviper_grouped_heatmap(msVIPER_ACRG_TCGA_comparison)
plot_msviper_grouped_heatmap(msVIPER_TCGA_ACRG_comparison)
#----------------über beide Kohorten:
get_robust_subspecific_regulators(msVIPER_ACRG_TCGA_comparison, msVIPER_TCGA_TCGA_comparison,
                                  "GS")
View(get_robust_subspecific_regulators(msVIPER_ACRG_TCGA_comparison, msVIPER_TCGA_TCGA_comparison,
                                  "MSI"))
View(get_robust_subspecific_regulators(msVIPER_ACRG_TCGA_comparison, msVIPER_TCGA_TCGA_comparison,
                                       "GS"))

#------------------Shadow_Viper-------------------------------------------------
MR_GS_Shadow <- shadow(msVIPER_TCGA_TCGA$GS, regulators = 50)
summary(msVIPER_TCGA_TCGA$GS)
summary(MR_GS_Shadow)
#---------------------------Plot------------------------------------------------
plot_msviper_grouped_heatmap(msVIPER_ACRG_TCGA_comparison, top_n = 50)
plot_msviper_grouped_heatmap(msVIPER_TCGA_TCGA_comparison, top_n = 50)
plot_msviper_grouped_heatmap(msVIPER_ACRG_ACRG_comparison, top_n = 50)
plot_msviper_grouped_heatmap(msVIPER_TCGA_ACRG_comparison, top_n = 50)

exp_list <- list(ACRG_TCGA = msVIPER_ACRG_TCGA_comparison, 
                 ACRG_ACRG = msVIPER_ACRG_ACRG_comparison,
                 TCGA_TCGA = msVIPER_TCGA_TCGA_comparison,
                 TCGA_ACRG = msVIPER_TCGA_ACRG_comparison, 
                 diffuse = diff_EMT_GS_comp,
                 SURV_ACRG = cox_dfACRG,
                 SURV_TCGA = cox_dfTCGA)





library(writexl)
write_xlsx(el, "ms_viper_comp.xlsx")



plot_msviper_grouped_heatmap <- function(comp_table, top_n = 50) {
        library(pheatmap)
        library(dplyr)
        library(tidyr)
        
        # 1. Vorbereitung & Sortierung nach dem Subtyp mit dem höchsten NES
        plot_data <- comp_table %>%
                head(top_n) %>%
                rowwise() %>%
                mutate(
                        max_nes_val = max(c_across(starts_with("NES_")), na.rm = TRUE),
                        # Finde den Spaltennamen des maximalen NES
                        top_subtype = names(dplyr::select(., starts_with("NES_")))[which.max(c_across(starts_with("NES_")))]
                ) %>%
                ungroup() %>%
                arrange(top_subtype, desc(max_nes_val))
        
        # 2. Matrix extrahieren (mit explizitem dplyr::select)
        hm_matrix <- plot_data %>% 
                dplyr::select(starts_with("NES_")) %>% 
                as.matrix()
        
        # 3. Beschriftung: Sicherer Umgang mit SYMBOL und GENENAME
        if("GENENAME" %in% colnames(plot_data)) {
                rownames(hm_matrix) <- paste0(plot_data$SYMBOL, " (", plot_data$GENENAME, ")")
        } else {
                rownames(hm_matrix) <- plot_data$SYMBOL
        }
        
        colnames(hm_matrix) <- gsub("NES_", "", colnames(hm_matrix))
        
        # 4. Gaps berechnen (erzeugt optische Trennung zwischen den Gruppen)
        row_gaps <- which(!duplicated(plot_data$top_subtype))[-1] - 1
        
        # 5. Heatmap plotten
        pheatmap(hm_matrix, 
                 main = paste("Top", top_n, "Master Regulators (gruppiert)"),
                 color = colorRampPalette(c("royalblue4", "white", "firebrick3"))(100),
                 breaks = seq(-4, 4, length.out = 101),
                 cluster_rows = FALSE, # Wichtig für die Gruppierung
                 cluster_cols = TRUE, 
                 border_color = "white",
                 fontsize_row = 8,
                 gaps_row = row_gaps,
                 angle_col = 45)
}



#------------Summary------------------------------------------------------------

View(msVIPER_TCGA_TCGA_comparison)
summary(msVIPER_ACRG_TCGA$GS)

msVIPER_TCGA_TCGA$GS$es$nes["EBF3"]



#----------------------Proteinaktivitätsmatrix
vpresTCGA <- viper(eset = exprs(dsetT), regulon = regT) 

vpresACRG <- viper(eset = exprs(dsetA), regulon = regA)

#-------------Survival Analyse TCGA------------------------------
vpres_cox_resultsTCGA <- t(apply(
        vpresTCGA, 
        1, 
        run_gene_cox1, 
        surv_data = pData(dsetT),
        time_col = "OS_MONTHS",
        event_col = "OS_STATUS",
        confounders = c("AGE", "SEX", "AJCC")
))


# 2. In die Main-Pipeline einbauen
cox_dfTCGA <- vpres_cox_resultsTCGA %>%
        as.data.frame() %>%
        rownames_to_column(var = "SYMBOL") %>%
        mutate(FDR = p.adjust(P, method = "BH")) %>%
        left_join(gene_atlas, by = "SYMBOL") %>%
        left_join(hallmarks_flat, by = "SYMBOL") %>%
        arrange(FDR)
head(cox_dfTCGA)
# ACRG
vpres_cox_resultsACRG <- t(apply(
        vpresACRG, 
        1, 
        run_gene_cox1, 
        surv_data = pData(dsetA),
        time_col = "OS_mo",
        event_col = "OS_STATUS",
        confounders = c("age", "gender", "ajcc_stage")
))
cox_dfACRG <- vpres_cox_resultsACRG %>%
        as.data.frame() %>%
        rownames_to_column(var = "SYMBOL") %>%
        mutate(FDR = p.adjust(P, method = "BH")) %>%
        left_join(gene_atlas, by = "SYMBOL") %>%
        left_join(hallmarks_flat, by = "SYMBOL") %>%
        arrange(FDR)
head(cox_dfACRG)
View(cox_dfACRG)

#------------------------MS Viper auf Z-Scores der Gen-Cox-Regression----
# Eingang sind die Vektoren Z-Scores cox_Z_TCGA und cox_Z_ACRG
library(viper)
cox_viper_TCGA <- msviper(ges = cox_Z_TCGA, 
                         regulon = regT, 
                         ges.filter = FALSE)

cox_viper_ACRG <- msviper(ges = cox_Z_ACRG, 
                          regulon = regA, 
                          ges.filter = FALSE)

summary(cox_viper_ACRG)
summary(cox_viper_TCGA)


#----------------- Analyse EMT------------------------------------------
load("msVIPER_full_objects.RData")
cox_viper_ACRG
msVIPER_ACRG_ACRG$EMT
msVIPER_TCGA_TCGA$GS

dsetA <- readRDS("ACRG_EXPR_META_plusnormals.rds")
metaA <- pData(dsetA)

#------------msVIPER EMT vs. Gesunde--------------------------------------------------------
nmACRG_EMT_vs_NA1 <- ttestNull(dsetA, "subtypeACRG", "EMT",
                              NA, per = 10)
sigACRG_EMT_vs_NA1 <- rowTtest(dsetA, "subtypeACRG", "EMT", 
                              NA)
sig_z1 <- (qnorm(sigACRG_EMT_vs_NA1$p.value/2, lower.tail = FALSE) * 
                  sign(sigACRG_EMT_vs_NA1$statistic))[, 1]
msACRG_EMT_vs_NA1 <- msviper(sig_z, regA, nmACRG_EMT_vs_NA1)


head(nmACRG_EMT_vs_NA1)
head(nmACRG_EMT_vs_NA2)
# 4. Z-Score Signatur berechnen
sig_z2 <- (qnorm(sigACRG_EMT_vs_NA$p.value/2, lower.tail = FALSE) * 
                  sign(sigACRG_EMT_vs_NA2$statistic))[, 1]

# 5. msVIPER
msACRG_EMT_vs_NA2 <- msviper(sig_z2, regA, nmACRG_EMT_vs_NA2)






summary(msACRG_EMT_vs_NA)
plot(msACRG_GS, cex = .8)

MSVIPER_EMT_complist <- list(Survival_ACRG = cox_viper_ACRG,
                             Survival_TCGA = cox_viper_TCGA,
                             GS_vs_other = msVIPER_TCGA_TCGA$GS,
                             EMT_vs_other = msVIPER_ACRG_ACRG$EMT,
                             #diff_vs_others = msACRG_diffuse,
                             tumor_vs_normal = msACRG_CAvsControl)
saveRDS(MSVIPER_EMT_complist, file = "MSVIPER_EMT_complist.rds")

# Später wieder laden
MSVIPER_EMT_complist <- readRDS("MSVIPER_EMT_complist.rds")
msVIPER_EMT_comparison <- MSVIPER_EMT_complist$msVIPER_EMT_comparison

msVIPER_EMT_comparison <- compare_msviper_results_simple(MSVIPER_EMT_complist,
                                                  min_nes = 1, fdr_cutoff = 0.05)
master_comparison_norm <- msVIPER_EMT_comparison %>% 
        mutate(across(starts_with("NES_"), ~ as.numeric(scale(.)))) %>% 
        rowwise() %>% 
        mutate(AVG_NES = mean(c_across(starts_with("NES_")), na.rm = TRUE)) %>% 
        ungroup()
View(msVIPER_EMT_comparison)
View(master_comparison_norm)
library(dplyr)
library(pheatmap)


# 1. Top 20 filtern, sortieren und Spalten wählen
plot_data <- master_comparison_norm %>%
        slice_max(AVG_NES, n = 50, with_ties = FALSE) %>%
        arrange(desc(AVG_NES)) %>%
        dplyr::select(starts_with("NES_")) # Nur die numerischen Spalten für den Plot

# 2. Zeilennamen für die Beschriftung setzen (z. B. Gen-/ID-Spalte nutzen)
rownames(plot_data) <- master_comparison_norm %>% 
        slice_max(AVG_NES, n = 50, with_ties = FALSE) %>% 
        arrange(desc(AVG_NES)) %>% 
        pull(SYMBOL) # Ersetze 'Gene_ID' mit deiner ID-Spalte

# 3. Heatmap direkt plotten
pheatmap(plot_data, cluster_rows = FALSE, cluster_cols = TRUE, 
         color = colorRampPalette(c("blue", "white", "red"))(50))

View(master_comparison_norm)


msViper


plot_msviper_grouped_heatmap(master_comparison_norm)
plot_msviper_normalized_heatmap(master_comparison_norm)
View(master_comparison_norm)

compare_msviper_results_simple <- function(msviper_list, min_nes = 2, fdr_cutoff = 1) {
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
        
        # 2. Alle Signaturen über das Gen-Symbol mergen
        master_comparison <- purrr::reduce(df_list, full_join, by = "SYMBOL")
        
        # 3. Size-Spalten zu einer einzigen Spalte zusammenfassen
        # (Nutzt dplyr::select, um Konflikte mit dem viper-Paket zu vermeiden)
        master_comparison <- master_comparison %>%
                mutate(Size = rowMeans(dplyr::select(., starts_with("Size_")), na.rm = TRUE)) %>%
                dplyr::select(SYMBOL, Size, everything()) %>%
                dplyr::select(-starts_with("Size_"))
        
        # 4. Filtern nach NES-Stärke und FDR-Schwelle
        top_table <- master_comparison %>%
                filter(
                        if_any(starts_with("FDR_"), ~ . < fdr_cutoff) & 
                                if_any(starts_with("NES_"), ~ abs(.) > min_nes)
                ) %>%
                # Sortierung nach der stärksten absoluten Veränderung (über alle Spalten hinweg)
                rowwise() %>%
                mutate(max_abs_nes = max(abs(c_across(starts_with("NES_"))), na.rm = TRUE)) %>%
                ungroup() %>%
                arrange(desc(max_abs_nes)) %>%
                dplyr::select(-max_abs_nes)
        
        return(top_table)
}

compare_msviper_results_simple_rank <- function(msviper_list, min_nes = 2, fdr_cutoff = 1) {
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
        
        # 2. Alle Signaturen über das Gen-Symbol mergen
        master_comparison <- purrr::reduce(df_list, full_join, by = "SYMBOL")
        
        # 3. Size-Spalten zu einer einzigen Spalte zusammenfassen
        master_comparison <- master_comparison %>%
                mutate(Size = rowMeans(dplyr::select(., starts_with("Size_")), na.rm = TRUE)) %>%
                dplyr::select(SYMBOL, Size, everything()) %>%
                dplyr::select(-starts_with("Size_"))
        
        # 4. Filtern nach NES-Stärke und FDR-Schwelle
        top_table <- master_comparison %>%
                filter(
                        if_any(starts_with("FDR_"), ~ . < fdr_cutoff) & 
                                if_any(starts_with("NES_"), ~ abs(.) > min_nes)
                ) %>%
                # Sortierung nach der stärksten absoluten Veränderung
                rowwise() %>%
                mutate(max_abs_nes = max(abs(c_across(starts_with("NES_"))), na.rm = TRUE)) %>%
                ungroup() %>%
                dplyr::arrange(desc(max_abs_nes)) %>%
                dplyr::select(-max_abs_nes)
        
        # 5. Ranking pro Kategorie nach höchstem NES einfügen
        for (st in names(msviper_list)) {
                nes_col <- paste0("NES_", st)
                rank_col <- paste0("Rank_", st)
                
                top_table <- top_table %>%
                        dplyr::mutate(!!rank_col := min_rank(dplyr::desc(!!sym(nes_col))))
        }
        
        # 6. Neue Spalte: Mittelwert des Rankings über alle Rank_-Spalten berechnen
        top_table <- top_table %>%
                rowwise() %>%
                mutate(Mean_Rank = rowMeans(dplyr::select(cur_data(), starts_with("Rank_")), na.rm = TRUE)) %>%
                ungroup()
        
        return(top_table)
}






#--------------------------------------------------------

compare_msviper_results <- function(msviper_list, pathway_db, gene_atlas, min_nes = 2, fdr_cutoff = 1) {
        library(dplyr)
        library(purrr)
        library(tidyr)
        
        # 1. Daten extrahieren (NES, FDR und Size)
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
        
        # 2. Mergen
        master_comparison <- purrr::reduce(df_list, full_join, by = "SYMBOL")
        
        # 3. Size-Spalten konsolidieren (da sie fast immer identisch sind)
        # Wir erstellen eine einzige 'Size' Spalte und entfernen die subtypspezifischen Size-Spalten
        master_comparison <- master_comparison %>%
                mutate(Size = rowMeans(dplyr::select(., starts_with("Size_")), na.rm = TRUE)) %>%
                dplyr::select(-starts_with("Size_"))
        
        # 4. Atlas und Pathways Join
        clean_atlas <- gene_atlas %>% distinct(SYMBOL, .keep_all = TRUE)
        pathway_mapping <- pathway_db %>%
                group_by(SYMBOL) %>%
                summarise(Pathways = paste(unique(gs_name), collapse = "; "), .groups = "drop")
        
        final_table <- master_comparison %>%
                left_join(clean_atlas %>% select(SYMBOL, GENENAME), by = "SYMBOL") %>%
                left_join(pathway_mapping, by = c("SYMBOL" = "SYMBOL")) %>%
                mutate(GENENAME = ifelse(is.na(GENENAME), "unknown", GENENAME)) %>%
                dplyr::select(SYMBOL, GENENAME, Size, Pathways, everything())
        
        # 5. Filtern und Sortieren
        top_table <- final_table %>%
                filter(if_any(starts_with("FDR_"), ~ . < fdr_cutoff) & 
                               if_any(starts_with("NES_"), ~ abs(.) > min_nes)) %>%
                rowwise() %>%
                mutate(max_abs_nes = max(abs(c_across(starts_with("NES_"))), na.rm = TRUE)) %>%
                ungroup() %>%
                arrange(desc(max_abs_nes)) %>%
                dplyr::select(-max_abs_nes)
        
        return(top_table)
}

compare_msviper_results <- function(msviper_list, pathway_db, gene_atlas, min_nes = 2, fdr_cutoff = 1) {
        library(dplyr)
        library(purrr)
        library(tidyr)
        
        # 1. Daten extrahieren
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
        
        # 2. Mergen
        master_comparison <- purrr::reduce(df_list, full_join, by = "SYMBOL")
        
        # 3. Size konsolidieren (mit dplyr::select)
        master_comparison <- master_comparison %>%
                mutate(Size = rowMeans(dplyr::select(., starts_with("Size_")), na.rm = TRUE)) %>%
                dplyr::select(-starts_with("Size_"))
        
        # 4. Atlas und Pathways Join
        # WICHTIG: Prüfe ob pathway_db 'SYMBOL' oder 'gene_symbol' als Spalte hat!
        # Hier angepasst auf 'SYMBOL' laut deinem letzten Snippet:
        pathway_mapping <- pathway_db %>%
                group_by(SYMBOL) %>%
                summarise(Pathways = paste(unique(gs_name), collapse = "; "), .groups = "drop")
        
        clean_atlas <- gene_atlas %>% distinct(SYMBOL, .keep_all = TRUE)
        
        final_table <- master_comparison %>%
                left_join(clean_atlas %>% dplyr::select(SYMBOL, GENENAME), by = "SYMBOL") %>%
                left_join(pathway_mapping, by = "SYMBOL") %>%
                mutate(GENENAME = ifelse(is.na(GENENAME), "unknown", GENENAME)) %>%
                dplyr::select(SYMBOL, GENENAME, Size, Pathways, everything())
        
        # 5. Filtern und Sortieren
        top_table <- final_table %>%
                filter(if_any(starts_with("FDR_"), ~ . < fdr_cutoff) & 
                               if_any(starts_with("NES_"), ~ abs(.) > min_nes)) %>%
                rowwise() %>%
                mutate(max_abs_nes = max(abs(c_across(starts_with("NES_"))), na.rm = TRUE)) %>%
                ungroup() %>%
                arrange(desc(max_abs_nes)) %>%
                dplyr::select(-max_abs_nes)
        
        return(top_table)
}


head(hallmarks_flat)
# --- ANWENDUNG ---
# robust_GS <- get_robust_subspecific_regulators(table_TCGA, table_ACRG, "GS", fdr_cutoff = 0.05)
# View(robust_GS)



# --- ANWENDUNG ---
# comp_table <- compare_msviper_results(msVIPER_TCGA_results, m_t2g, gene_atlas)


