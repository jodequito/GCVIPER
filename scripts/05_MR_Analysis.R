
#--------------Master Regulator Analysis----------------------------------------
source("00_Generic_functions.R")
library(viper)
dsetT <- readRDS("TCGA_DSET_CLEAN.rds") # lade dset
regT <- readRDS("TF_network_TCGA.rds")  # lade Regulon aus ARACNE
dsetA <- readRDS("ACRG_EXPR_META_plusnormals.rds")
regA <- readRDS("TF_network_ACRG.rds")


#------------Viper TCGA GS------------------------------------------------------
# GS
sigTCGA_GS <- rowTtest(dsetT, "subtypeTCGA", "GS",
                c("MSI", "EBV", "CIN"))
sigTCGA_GS <- (qnorm(sigTCGA_GS$p.value/2, lower.tail = FALSE) * sign(sigTCGA_GS$statistic))[, 1]
nmTCGA_GS <- ttestNull(dsetT, "subtypeTCGA", "GS",
                       c("MSI", "EBV", "CIN"), per = 100)
msTCGA_GS <- msviper(sigTCGA_GS, regT, nmTCGA_GS)
summary(msTCGA_GS)
masterReg_TCGA_GS <- get_top_regulators_extended(
        msTCGA_GS, m_t2g, gene_atlas, n_top = 100)
plot(msTCGA_GS, cex=.8)

# MSI
sigTCGA_MSI <- rowTtest(dsetT, "subtypeTCGA", "MSI",
                       c("GS", "EBV", "CIN"))
sigTCGA_MSI <- (qnorm(sigTCGA_GS$p.value/2, lower.tail = FALSE) * sign(sigTCGA_GS$statistic))[, 1]
nmTCGA_MSI <- ttestNull(dsetT, "subtypeTCGA", "MSI",
                       c("GS", "EBV", "CIN"), per = 100)
msTCGA_MSI <- msviper(sigTCGA_GS, regT, nmTCGA_GS)
summary(msTCGA_MSI)

masterReg_TCGA_MSI <- get_top_regulators_extended(
        msTCGA_GS, m_t2g, gene_atlas, n_top = 100)
plot(msTCGA_GS, cex=.8)

library(viper)

# --- 1. GENOMISCH STABIL (GS) ---
# Signatur berechnen: GS vs. Rest
sigTCGA_GS <- rowTtest(dsetT, "subtypeTCGA", "GS", c("MSI", "EBV", "CIN"))
sigTCGA_GS <- (qnorm(sigTCGA_GS$p.value/2, lower.tail = FALSE) * sign(sigTCGA_GS$statistic))[, 1]
# Nullmodell (Permutationen)
nmTCGA_GS  <- ttestNull(dsetT, "subtypeTCGA", "GS", c("MSI", "EBV", "CIN"), per = 100)
# msVIPER Analyse
msTCGA_GS  <- msviper(sigTCGA_GS, regT, nmTCGA_GS)
masterReg_TCGA_GS <- get_top_regulators_extended(msTCGA_GS, m_t2g, gene_atlas, n_top = 100)
summary(msTCGA_GS)


# --- 2. MIKROSATELLITEN-INSTABIL (MSI) ---
sigTCGA_MSI <- rowTtest(dsetT, "subtypeTCGA", "MSI", c("GS", "EBV", "CIN"))
sigTCGA_MSI <- (qnorm(sigTCGA_MSI$p.value/2, lower.tail = FALSE) * sign(sigTCGA_MSI$statistic))[, 1]

nmTCGA_MSI  <- ttestNull(dsetT, "subtypeTCGA", "MSI", c("GS", "EBV", "CIN"), per = 100)

msTCGA_MSI  <- msviper(sigTCGA_MSI, regT, nmTCGA_MSI)
masterReg_TCGA_MSI <- get_top_regulators_extended(msTCGA_MSI, m_t2g, gene_atlas, n_top = 100)


# --- 3. EPSTEIN-BARR-VIRUS (EBV) ---
sigTCGA_EBV <- rowTtest(dsetT, "subtypeTCGA", "EBV", c("GS", "MSI", "CIN"))
sigTCGA_EBV <- (qnorm(sigTCGA_EBV$p.value/2, lower.tail = FALSE) * sign(sigTCGA_EBV$statistic))[, 1]

nmTCGA_EBV  <- ttestNull(dsetT, "subtypeTCGA", "EBV", c("GS", "MSI", "CIN"), per = 100)

msTCGA_EBV  <- msviper(sigTCGA_EBV, regT, nmTCGA_EBV)
masterReg_TCGA_EBV <- get_top_regulators_extended(msTCGA_EBV, m_t2g, gene_atlas, n_top = 100)


# --- 4. CHROMOSOMALE INSTABILITÄT (CIN) ---
sigTCGA_CIN <- rowTtest(dsetT, "subtypeTCGA", "CIN", c("GS", "MSI", "EBV"))
sigTCGA_CIN <- (qnorm(sigTCGA_CIN$p.value/2, lower.tail = FALSE) * sign(sigTCGA_CIN$statistic))[, 1]

nmTCGA_CIN  <- ttestNull(dsetT, "subtypeTCGA", "CIN", c("GS", "MSI", "EBV"), per = 200)

msTCGA_CIN  <- msviper(sigTCGA_CIN, regT, nmTCGA_CIN)
masterReg_TCGA_CIN <- get_top_regulators_extended(msTCGA_CIN, m_t2g, gene_atlas, n_top = 100)
View(masterReg_TCGA_CIN)

# --- VISUALISIERUNG (Beispiel GS) ---
# Du kannst die Plots für jeden Subtyp einzeln aufrufen
plot(msTCGA_GS, cex=.8, main = "Master Regulators: GS Subtype")

library(dplyr)
library(purrr)

# 1. Vorbereiten der Einzel-Listen
# Wir nehmen die NES-Werte für alle Regulatoren aus den msVIPER-Objekten
comparison_list <- list(
        GS  = data.frame(SYMBOL = names(msTCGA_GS$es$nes),  NES_GS  = msTCGA_GS$es$nes),
        MSI = data.frame(SYMBOL = names(msTCGA_MSI$es$nes), NES_MSI = msTCGA_MSI$es$nes),
        EBV = data.frame(SYMBOL = names(msTCGA_EBV$es$nes), NES_EBV = msTCGA_EBV$es$nes),
        CIN = data.frame(SYMBOL = names(msTCGA_CIN$es$nes), NES_CIN = msTCGA_CIN$es$nes)
)

# 2. Alle Tabellen über das SYMBOL mergen
master_comparison <- comparison_list %>% 
        purrr::reduce(full_join, by = "SYMBOL")

# 3. Gen-Namen aus dem Atlas hinzufügen für die Lesbarkeit
master_comparison <- master_comparison %>%
        left_join(gene_atlas %>% select(SYMBOL, GENENAME), by = "SYMBOL") %>%
        select(SYMBOL, GENENAME, everything())

# 4. Fokus auf die wichtigsten Regulatoren
# Wir filtern auf Regulatoren, die in mindestens einem Subtyp einen NES > 3 oder < -3 haben
top_comparison <- master_comparison %>%
        filter(if_any(starts_with("NES_"), ~ abs(.) > 0))

# Ergebnis anzeigen
View(top_comparison)

library(pheatmap)

# Matrix für die Heatmap vorbereiten
hm_matrix <- top_comparison %>% 
        select(starts_with("NES_")) %>% 
        as.matrix()
rownames(hm_matrix) <- top_comparison$SYMBOL

# Heatmap zeichnen
pheatmap(hm_matrix, 
         main = "Master Regulator Vergleich: TCGA Subtypen",
         color = colorRampPalette(c("blue", "white", "red"))(100),
         display_numbers = FALSE, 
         clustering_method = "ward.D2")












#--------------Viper ACRG GS----------------------------------------------------
nmACRG_GS <- ttestNull(dsetA, "subtypeTCGA", "GS",
                        c("MSI", "EBV", "CIN"), per = 100)
sigACRG_GS <- rowTtest(dsetA, "subtypeTCGA", "GS",
                      c("MSI", "EBV", "CIN"))
sigACRG_GS <- (qnorm(sigACRG_GS$p.value/2, lower.tail = FALSE) * sign(sigACRG_GS$statistic))[, 1]
msACRG_GS1 <- msviper(sigACRG_GS, regA, nmACRG_GS1)
summary(msACRG_GS)
plot(msACRG_GS, cex = .8)
masterReg_ACRG_GS1 <- get_top_regulators_extended(
        msACRG_GS1, m_t2g, gene_atlas, n_top = 100)
summary(msACRG_GS)





View(masterReg_ACRG_GS %>% inner_join(masterReg_TCGA_GS, by = "SYMBOL"))




library(ggplot2)
# Wir nehmen die Top 10 Up und Top 10 Down für die Übersicht
plot_data <- rbind(head(masterReg_ACRG_GS, 10), tail(masterReg_ACRG_GS, 10))

ggplot(plot_data, aes(x = reorder(SYMBOL, NES), y = NES, fill = NES)) +
        geom_col() +
        coord_flip() + # Horizontale Balken sind besser lesbar
        scale_fill_gradient2(low = "royalblue3", mid = "white", high = "firebrick3") +
        labs(title = "Top Master Regulators (ACRG)",
             subtitle = "Sortiert nach Protein-Aktivität (NES)",
             x = "Regulator (Symbol)", 
             y = "Normalized Enrichment Score (NES)") +
        theme_minimal()

ggplot(plot_data, aes(x = NES, y = reorder(SYMBOL, NES))) +
        geom_point(aes(size = Size, color = FDR)) +
        scale_color_gradient(low = "red", high = "blue") + # Kleiner FDR = Rot
        geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
        labs(title = "Regulator Significance vs. Activity",
             x = "Activity (NES)",
             y = "Regulator",
             size = "Regulon Size",
             color = "FDR") +
        theme_bw()


all_regs <- data.frame(
        SYMBOL = names(msACRG_GS$es$nes),
        NES = msACRG_GS$es$nes,
        p_value = msACRG_GS$es$p.value
) %>% mutate(FDR = p.adjust(p_value, method = "BH"))

ggplot(all_regs, aes(x = NES, y = -log10(FDR))) +
        geom_point(aes(color = abs(NES) > 2 & FDR < 0.05), alpha = 0.5) +
        scale_color_manual(values = c("grey", "firebrick")) +
        geom_vline(xintercept = c(-2, 2), linetype = "dotted") +
        geom_hline(yintercept = -log10(0.05), linetype = "dotted") +
        theme_minimal() +
        theme(legend.position = "none") +
        labs(title = "VIPER Volcano Plot", x = "Aktivität (NES)", y = "-log10(FDR)")
sum(all_regs$NES < -2 & all_regs$FDR < 0.05)




#--------------------Generic Functions--------------------------
get_top_regulators_extended <- function(msviper_obj, pathway_db, gene_atlas, n_top = 20) {
        library(dplyr)
        library(tibble)
        
        # 1. Grunddaten extrahieren und FDR berechnen
        viper_res <- data.frame(
                SYMBOL  = names(msviper_obj$es$nes),
                NES     = msviper_obj$es$nes,
                p_value = msviper_obj$es$p.value,
                Size    = msviper_obj$es$size
        ) %>%
                mutate(FDR = p.adjust(p_value, method = "BH"))
        
        # 2. Top Up und Down (nach NES)
        top_up <- viper_res %>% arrange(desc(NES)) %>% head(n_top)
        top_down <- viper_res %>% arrange(NES) %>% head(n_top)
        combined_top <- bind_rows(top_up, top_down)
        
        # 3. Gen-Namen aus gene_atlas hinzufügen
        combined_top <- combined_top %>%
                left_join(gene_atlas %>% select(SYMBOL, GENENAME), by = "SYMBOL")
        
        # 4. Pathways aggregieren
        pathway_mapping <- pathway_db %>%
                filter(gene_symbol %in% combined_top$SYMBOL) %>%
                group_by(gene_symbol) %>%
                summarise(Pathways = paste(gs_name, collapse = "; "), .groups = "drop")
        
        # 5. Finales Merge und Spaltenordnung
        result <- combined_top %>%
                left_join(pathway_mapping, by = c("SYMBOL" = "gene_symbol")) %>%
                mutate(Pathways = ifelse(is.na(Pathways), "-", Pathways)) %>%
                select(SYMBOL, GENENAME, NES, p_value, FDR, Size, Pathways) %>%
                arrange(desc(NES))
        
        return(result)
}

# Aufruf:
# final_table <- get_top_regulators_extended(msACRG_GS, m_t2g, gene_atlas)


# Aufruf:
# result_table <- get_top_regulators_with_pathways(msACRG_GS, m_t2g)

#-------------------GSEA------------------------
library(clusterProfiler)
library(msigdbr)

# 1. NES-Werte extrahieren (als benannter Vektor)
viper_scores <- msTCGA_GS$es$nes
viper_scores <- sort(viper_scores, decreasing = TRUE)
if(is.null(names(viper_scores))) stop("viper_scores hat keine Namen (Gen-Symbole)!")

# 3. Pathway-Datenbank laden
library(msigdbr)
m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
        dplyr::select(gs_name, gene_symbol)

# 4. GSEA ausführen
library(clusterProfiler)
gsea_res <- GSEA(viper_scores, 
                 TERM2GENE = m_t2g, 
                 pvalueCutoff = 0.05,
                 verbose = FALSE,
                 seed = 123)

gsea_df <- as.data.frame(gsea_res)
View(gsea_df)
# Die Top 10 aktivierten Pathways anzeigen




#-----------------Anreicherung und Analyse der VIPER Ergebnisse-----------------
## Verknüpfung mit Gene-Atlas (erzeugt in Skript 03 Geneset analysis)
mr_GS <- mr_GS%>%left_join(gene_atlas, by = c("Regulon" = "SYMBOL"))
library(limma)
mr_CAM_GS <- cameraPR(mr_GSv, gene_sets)
View(mr_CAM_GS)
mr_GS[mr_GS$p.value < 0.05, ]
head(mr_GS)


# MSigDB Hallmarks (H) oder Curated Pathways (C2) laden
m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
        dplyr::select(gs_name, gene_symbol)
# Deine signifikanten TFs extrahieren
my_tfs <- mr_GS$Regulon[mr_GS$p.value < 0.05]

# Enrichment Analyse gegen MSigDB
pathway_enrich <- enricher(gene = my_tfs, 
                           TERM2GENE = m_t2g)
library(clusterProfiler)
#BiocManager::install("clusterProfiler")
# Ergebnisse anzeigen
View(as.data.frame(pathway_enrich))
head(mr_GS)




# 1. Extrahiere die Gene (TFs) pro Pathway aus dem enricher-Objekt
# 'ego' ist hier dein Ergebnis-Objekt vom enricher
enrich_df <- as.data.frame(pathway_enrich) 

# 2. Funktion, um den mittleren NES für die Gene in jedem Pathway zu berechnen
enrich_with_direction <- enrich_df %>%
        # Trenne die Liste der Gene (geneID) in einzelne Zeilen auf
        separate_rows(geneID, sep = "/") %>%
        # Hole die NES-Werte aus deiner mr_GS Tabelle dazu
        left_join(mr_GS %>% select(Regulon, NES), by = c("geneID" = "Regulon")) %>%
        # Gruppiere wieder nach Pathway und berechne den durchschnittlichen NES
        group_by(ID) %>%
        summarise(
                Avg_NES = mean(NES, na.rm = TRUE),
                Description = dplyr::first(Description),
                p.adjust = dplyr::first(p.adjust),
                Count = n()
        ) %>%
        arrange(p.adjust)
enrich_with_direction

#---------------------- Anreichern der Viper Summary-------------------
get_top_regulators_with_pathways <- function(msviper_obj, pathway_db, n_top = 20) {
        library(dplyr)
        library(tibble)
        
        # 1. Extrahiere NES und Namen aus der spezifischen Struktur $es$nes
        # Wir nutzen names(), um die Gen-Symbole zu erhalten
        nes_values <- msviper_obj$es$nes
        
        viper_res <- data.frame(
                Gene_Symbol = names(nes_values),
                NES = as.numeric(nes_values)
        ) %>%
                # P-Werte liegen meist parallel dazu in $es$pvalue
                mutate(p_value = as.numeric(msviper_obj$es$pvalue))
        
        # 2. Top Up und Down Regulatoren identifizieren
        top_up <- viper_res %>% arrange(desc(NES)) %>% head(n_top)
        top_down <- viper_res %>% arrange(NES) %>% head(n_top)
        combined_top <- bind_rows(top_up, top_down)
        
        # 3. Pathways aus der Referenz-DB (m_t2g) aggregieren
        pathway_mapping <- pathway_db %>%
                # Sicherstellen, dass die Spaltennamen in m_t2g korrekt sind (gene_symbol)
                filter(gene_symbol %in% combined_top$Gene_Symbol) %>%
                group_by(gene_symbol) %>%
                summarise(Pathways = paste(gs_name, collapse = "; "), .groups = "drop")
        
        # 4. Zusammenführen
        result <- combined_top %>%
                left_join(pathway_mapping, by = c("Gene_Symbol" = "gene_symbol")) %>%
                mutate(Pathways = ifelse(is.na(Pathways), "kein Pathway-Match in DB", Pathways)) %>%
                arrange(desc(NES))
        
        return(result)
}

# --- ANWENDUNG ---
# result_table <- get_top_regulators_with_pathways(msACRG_GS, m_t2g)


# --- ANWENDUNG ---
# final_list <- get_top_regulators_with_pathways(msTCGA_GS, m_t2g)
# View(final_list)



