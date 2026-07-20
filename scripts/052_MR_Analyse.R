#--------------Master Regulator Analysis----------------------------------------
rm(list = ls())
source("00_Generic_functions.R")
library(viper)
dsetT <- readRDS("TCGA_DSET_CLEAN.rds") # lade dset
regT <- readRDS("TF_network_TCGA.rds")  # lade Regulon aus ARACNE
dsetA <- readRDS("ACRG_EXPR_META_plusnormals.rds")
regA <- readRDS("TF_network_ACRG.rds")

MSVIPER_EMT_complist <- readRDS("MSVIPER_EMT_complist.rds")
load("msVIPER_full_objects.RData")


#--------------EMT Analyse------------------------------------------------------
complistEMT <- list(
        Tumor_vs_normal = MSVIPER_EMT_complist$tumor_vs_normal,
        Survival = MSVIPER_EMT_complist$Survival_ACRG,
        diffuse = MSVIPER_EMT_complist$diff_vs_others,
        EMT = MSVIPER_EMT_complist$EMT_vs_other
)
EMT_comp <- compare_msviper_results_simple_rank(complistEMT)
        
EMT_comp <- EMT_comp %>%
        #mutate(NES_Survival = as.numeric(scale(NES_Survival)))%>%
        rowwise() %>%
        mutate(maxFDR = max(c_across(starts_with("FDR_")), na.rm = TRUE)) %>%
        ungroup() %>%
        filter(maxFDR < 0.05) %>%
        mutate(Same_direction = if_all(starts_with("NES_"), ~ . > 0) | 
                       if_all(starts_with("NES_"), ~ . < 0)) %>%
        mutate(Rank_EMT_SURV_DIFF = rowMeans(cbind(Rank_diffuse, Rank_EMT, Rank_Survival), na.rm = TRUE))

EMT_compHM <- EMT_comp%>%
        left_join(gene_atlas, by = "SYMBOL") %>%
        left_join(gene_mapping, by = "SYMBOL") %>%
        relocate(GENENAME, Hallmark_Pathways, .after = SYMBOL)
View(EMT_compHM)

#-----------------CIN-Analyse---------------------------------------------------
complistCIN <- list(
        Tumor_vs_normal = MSVIPER_EMT_complist$tumor_vs_normal,
        Survival = MSVIPER_EMT_complist$Survival_ACRG,
        diffuse = MSVIPER_EMT_complist$diff_vs_others,
        CIN = msVIPER_ACRG_TCGA$CIN
)
CIN_comp <- compare_msviper_results_simple_rank(complistCIN)

CIN_comp <- CIN_comp %>%
        rowwise() %>%
        mutate(maxFDR = max(c_across(starts_with("FDR_")), na.rm = TRUE)) %>%
        ungroup() %>%
        filter(maxFDR < 0.05) %>%
        # Dynamisch und ohne rowwise(): Prüft, ob alle > 0 ODER alle < 0 sind
        mutate(Same_direction = if_all(starts_with("NES_"), ~ . > 0) | 
                       if_all(starts_with("NES_"), ~ . < 0))
View(CIN_comp)
CIN_compHM <- CIN_comp%>%
        left_join(gene_atlas, by = "SYMBOL") %>%
        left_join(gene_mapping, by = "SYMBOL") %>%
        relocate(GENENAME, Hallmark_Pathways, .after = SYMBOL)
View(CIN_compHM)

export_list = list(EMT = EMT_compHM,
                   CIN = CIN_compHM)
write_xlsx(export_list, "msViperResults/msViper_ACRG_EMT.xlsx")

library(pheatmap)
library(dplyr)
#--------------Heatmap über alle normierten Z-Werte, Top NES absolut------------
# 1. ALLE NES-Spalten einheitlich normieren (Z-Score)
heatmap_data <- EMT_compHM %>%
        mutate(across(starts_with("NES_"), ~ as.numeric(scale(.)))) %>%
        
        # 2. Jetzt sind alle Spalten vergleichbar -> Top 30 ermitteln
        mutate(max_abs_NES = do.call(pmax, c(abs(select(., starts_with("NES_"))), na.rm = TRUE))) %>%
        slice_max(max_abs_NES, n = 50, with_ties = FALSE) %>%
        mutate(Row_Label = paste0(SYMBOL, " (", GENENAME, ")"))

# 3. Matrix für pheatmap extrahieren
matrix_data <- heatmap_data %>%
        select(starts_with("NES_")) %>%
        as.matrix()

rownames(matrix_data) <- heatmap_data$Row_Label
colnames(matrix_data) <- gsub("NES_", "", colnames(matrix_data))

# 4. Plotten (Farbskala passt jetzt perfekt für alle Spalten von -3 bis +3)
pheatmap(
        matrix_data, 
        color = colorRampPalette(c("blue", "white", "red"))(50), 
        fontsize_row = 9,
        main = "Top 50 absolute normalized NES-Werte, FDR < 0.05"
)
#--------------- Heatmap der Top 50 nach Mean Rank------------------------------
library(pheatmap)
library(dplyr)

# 1. ALLE NES-Spalten einheitlich normieren (Z-Score) und Top 50 nach Mean_Rank filtern
heatmap_data <- EMT_compHM %>%
        mutate(across(starts_with("NES_"), ~ as.numeric(scale(.)))) %>%
        # Filter nach dem besten (niedrigsten) Mean_Rank
        slice_min(Mean_Rank, n = 30, with_ties = FALSE) %>%
        mutate(Row_Label = paste0(SYMBOL, " (", GENENAME, ")"))%>%
        arrange(Mean_Rank) 

# 2. Matrix für pheatmap extrahieren
matrix_data <- heatmap_data %>%
        select(starts_with("NES_")) %>%
        as.matrix()

rownames(matrix_data) <- heatmap_data$Row_Label
colnames(matrix_data) <- gsub("NES_", "", colnames(matrix_data))

# 3. Plotten für die Top 50 (Schriftgröße leicht reduziert auf 8 für bessere Lesbarkeit)
pheatmap(
        matrix_data, 
        color = colorRampPalette(c("blue", "white", "red"))(50), 
        cluster_rows = FALSE,
        fontsize_row = 8,
        main = "Top 30 Master Regulators (NES) sorted by Mean Rank"
)







#--------------------------------------------------------------------------------
#------------------Other Cohorts ------------------------------------------------
dsetShanxi <- readRDS("other_cohorts/GSE29272_17042026_dset.rds")
metaShanxi <- pData(dsetShanxi)

library(limma)
library(Biobase) # Benötigt für exprs() und pData() bei ExpressionSets

dsetShanxi <- readRDS("other_cohorts/GSE29272_17042026_dset.rds")
metaShanxi <- pData(dsetShanxi)

# Faktor für die Probenarten erstellen
stSh <- as.factor(dsetShanxi$sample_type)

# Plot: exprs() stellt sicher, dass die reine Matrix übergeben wird
plotMDS(exprs(dsetShanxi), 
        gene.selection = "common",    # Erzwingt die exakte MDS/PCA-Berechnung
        dim.plot = c(1, 2),           # PC1 auf X-Achse, PC2 auf Y-Achse
        col = as.numeric(stSh),       # Nutzt den numerischen Faktor für Farben
        pch = 19,                     # Solide Punkte als Symbol
        main = "Shanxi - MDS Plot")

# Legende korrigiert: stSh statt st genutzt
legend("topright", legend = levels(stSh), col = 1:nlevels(stSh), pch = 19)

exp_shanxi <- exprs(dsetShanxi)
library(GCclassifier)
shanxi_A <- classifyGC(
        Expr = exp_shanxi,           # Dein TCGA ExpressionSet
        method = "ACRG",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL"      # Typ der Gen-IDs (meist SYMBOL oder ENSEMBL)
)
# --> GC-Classifier läuft nicht durch, da zu wenige Gene

dsetJonsei <- readRDS("other_cohorts/GSE13861_10052026_dset.rds")
metaJonsei <- pData(dsetJonsei)
table(metaJonsei$sample_type)
JonseiA <- classifyGC(
        Expr = exprs(dsetJonsei),
        method = "ACRG",
        idType = "SYMBOL"
)

dsetJonsei$subtypeACRG <- JonseiA$subtype

dsetJonsei$subtypeACRG <- ifelse(dsetJonsei$sample_type == "normal", "normal", dsetJonsei$subtypeACRG)
stJon <- as.factor(dsetJonsei$subtypeACRG)
plotMDS(exprs(dsetJonsei), 
        gene.selection = "common",    # Erzwingt die exakte MDS/PCA-Berechnung
        dim.plot = c(1, 2),           # PC1 auf X-Achse, PC2 auf Y-Achse
        col = as.numeric(stJon),       # Nutzt den numerischen Faktor für Farben
        pch = 19,                     # Solide Punkte als Symbol
        main = "Jonsei - MDS Plot")

# Legende korrigiert: stSh statt st genutzt
legend("topright", legend = levels(stJon), col = 1:nlevels(stJon), pch = 19)

#-------------------Korea Dataset-----------------------------------------------
dsetKoreaG <- readRDS("other_cohorts/GSE26899_10052026_dset.rds")
table(dsetKoreaG$sample_type)
stkor <- as.factor(dsetKoreaG$sample_type)
plotMDS(exprs(dsetKoreaG), 
        gene.selection = "common",    # Erzwingt die exakte MDS/PCA-Berechnung
        dim.plot = c(1, 2),           # PC1 auf X-Achse, PC2 auf Y-Achse
        col = as.numeric(stkor),       # Nutzt den numerischen Faktor für Farben
        pch = 19,                     # Solide Punkte als Symbol
        main = "KoreaG - MDS Plot")
legend("topright", legend = levels(stkor), col = 1:nlevels(stkor), pch = 19)
KoreaGA <- classifyGC(
        Expr = exprs(dsetKoreaG),
        method = "ACRG",
        idType = "SYMBOL"
)
dsetKoreaG$subtypeACRG <- KoreaGA$subtype
dsetKoreaG$subtypeACRG <- ifelse(dsetKoreaG$sample_type == "normal", "normal", dsetKoreaG$subtypeACRG)
table(dsetKoreaG$subtypeACRG)
stkor <- as.factor(dsetKoreaG$subtypeACRG)
plotMDS(exprs(dsetKoreaG), 
        gene.selection = "common",    # Erzwingt die exakte MDS/PCA-Berechnung
        dim.plot = c(1, 2),           # PC1 auf X-Achse, PC2 auf Y-Achse
        col = as.numeric(stkor),       # Nutzt den numerischen Faktor für Farben
        pch = 19,                     # Solide Punkte als Symbol
        main = "KoreaG - MDS Plot")
legend("topright", legend = levels(stkor), col = 1:nlevels(stkor), pch = 19)






#--------------------Jonsei MS-VIPER Analyse zum Profil Tumor vs. normal--------
##------------Jonsei-------------------------
# 1. Signatur berechnen
library(viper)
# 1. Signatur berechnen (Erste Zeile beibehalten)
sigJonsei_tumor_vs_normal <- rowTtest(dsetJonsei, "sample_type", "stad", "normal")
# Umrechnung in Z-Scores (angepasst auf Jonsei)
sigJonsei_tumor_vs_normal <- (qnorm(sigJonsei_tumor_vs_normal$p.value/2, lower.tail = FALSE) * 
                                        sign(sigJonsei_tumor_vs_normal$statistic))[, 1]
# 2. Nullmodell (Permutationen) explizit für Jonsei (stad vs. normal)
nmJonsei_tumor_vs_normal <- ttestNull(dsetJonsei, "sample_type", "stad", "normal", per = 1000)
# 3. msVIPER Analyse für Jonsei (unter Verwendung des passenden Netzwerks regT)
msJonsei_tumor_vs_normal <- msviper(sigJonsei_tumor_vs_normal, regA, nmJonsei_tumor_vs_normal)
summary(msJonsei_tumor_vs_normal)
#-----------------------Jonsei EMT (berechnet, GC-Classifier--------------------
sigJonsei_EMT <- rowTtest(dsetJonsei, "subtypeACRG", "MSS/EMT", 
                          c("MSI","MSS/TP53+", "MSS/TP53-"))

# Umrechnung in Z-Scores (angepasst auf Jonsei)
sigJonsei_EMT <- (qnorm(sigJonsei_EMT$p.value/2, lower.tail = FALSE) * 
                          sign(sigJonsei_EMT$statistic))[, 1]
# 2. Nullmodell (Permutationen) explizit für Jonsei (stad vs. normal)
nmJonsei_EMT <- ttestNull(dsetJonsei, "subtypeACRG", "MSS/EMT",
                          c("MSI", "MSS/TP53+", "MSS/TP53-"), per = 1000)
# 3. msVIPER Analyse für Jonsei (unter Verwendung des passenden Netzwerks regT)
msJonsei_EMT <- msviper(sigJonsei_EMT, regA, nmJonsei_EMT)
#-------------------------------------------------------------------------------

#--------- Vergleich mit Liste für Export und Heatmap-----------------
complistTN <- list(Jonsei_Tumor = msJonsei_tumor_vs_normal,
                   EMT_Jonsei = msJonsei_EMT,
                   ACRG_Tumor = MSVIPER_EMT_complist$tumor_vs_normal,
                   EMT = msVIPER_ACRG_ACRG$EMT
                   )
msViper_comp_Jonsei_ACRG <- compare_msviper_results_simple_rank(complistTN)
View(msViper_comp_Jonsei_ACRG)
msViper_comp_Jonsei_ACRGHM <- msViper_comp_Jonsei_ACRG%>%
        left_join(gene_atlas, by = "SYMBOL") %>%
        left_join(gene_mapping, by = "SYMBOL") %>%
        relocate(GENENAME, Hallmark_Pathways, .after = SYMBOL)%>%
        rowwise() %>%
        mutate(maxFDR = max(c_across(starts_with("FDR_")), na.rm = TRUE)) %>%
        ungroup() %>%
        filter(maxFDR < 0.25)

write_xlsx(msViper_comp_Jonsei_ACRGHM, "msViperResults/msViper_jonsei_comparison1.xlsx")

library(pheatmap)

#--------------Heatmap über alle normierten Z-Werte, Top NES absolut------------
# 1. ALLE NES-Spalten einheitlich normieren (Z-Score)
heatmap_data <- msViper_comp_Jonsei_ACRGHM %>%
        mutate(across(starts_with("NES_"), ~ as.numeric(scale(.)))) %>%
        
        # 2. Jetzt sind alle Spalten vergleichbar -> Top 30 ermitteln
        mutate(max_abs_NES = do.call(pmax, c(abs(select(., starts_with("NES_"))), na.rm = TRUE))) %>%
        slice_max(max_abs_NES, n = 50, with_ties = FALSE) %>%
        mutate(Row_Label = paste0(SYMBOL, " (", GENENAME, ")"))

# 3. Matrix für pheatmap extrahieren
matrix_data <- heatmap_data %>%
        select(starts_with("NES_")) %>%
        as.matrix()
matrix_data
rownames(matrix_data) <- heatmap_data$Row_Label
colnames(matrix_data) <- gsub("NES_", "", colnames(matrix_data))

# 4. Plotten (Farbskala passt jetzt perfekt für alle Spalten von -3 bis +3)
pheatmap(
        matrix_data, 
        color = colorRampPalette(c("blue", "white", "red"))(50), 
        fontsize_row = 9,
        main = "Top absolute normalized NES values, FDR < 0.25"
)


#--------------------------TCGA-------------------------------------------------
## PCA
stT <- as.factor(dsetT$subtypeTCGA)
plotMDS(exprs(dsetT), 
        gene.selection = "common",    # Erzwingt die exakte MDS/PCA-Berechnung
        dim.plot = c(1, 2),           # PC1 auf X-Achse, PC2 auf Y-Achse
        col = as.numeric(stT),       # Nutzt den numerischen Faktor für Farben
        pch = 19,                     # Solide Punkte als Symbol
        main = "TCGA - MDS Plot")
legend("topright", legend = levels(stT), col = 1:nlevels(stT), pch = 19)

#------------- MS Viper Profile EMT TCGA, ACRG, Jonsei--------------------------
complistEMT_all <- list(EMT_Jonsei = msJonsei_EMT,
                   EMT_ACRG = msVIPER_ACRG_ACRG$EMT,
                   EMT_TCGA = msVIPER_TCGA_ACRG$EMT,
                   Surv_TCGA = MSVIPER_EMT_complist$Survival_TCGA,
                   Surv_ACRG = MSVIPER_EMT_complist$Survival_ACRG
)
msViper_comp_EMT_all <- compare_msviper_results_simple_rank(complistEMT_all)

msViper_comp_EMT_allHM <- msViper_comp_EMT_all%>%
        left_join(gene_atlas, by = "SYMBOL") %>%
        left_join(gene_mapping, by = "SYMBOL") %>%
        relocate(GENENAME, Hallmark_Pathways, .after = SYMBOL)%>%
        rowwise() %>%
        mutate(maxFDR = max(c_across(starts_with("FDR_")), na.rm = TRUE)) %>%
        ungroup() %>%
        filter(if_all(starts_with("NES"), ~ !is.na(.)))
        #filter(maxFDR < 0.05)
head(msViper_comp_EMT_allHM)
write_xlsx(msViper_comp_EMT_allHM, "msViperResults/msViper_EMT_Surv_all.xlsx")

library(pheatmap)

#--------------Heatmap über alle normierten Z-Werte, Top NES absolut------------
# 1. ALLE NES-Spalten einheitlich normieren (Z-Score)
heatmap_data <- msViper_comp_EMT_allHM %>%
        mutate(across(starts_with("NES_"), ~ as.numeric(scale(.)))) %>%
        filter(maxFDR < 0.05)%>%
        # 2. Jetzt sind alle Spalten vergleichbar -> Top 30 ermitteln
        mutate(max_abs_NES = do.call(pmax, c(abs(select(., starts_with("NES_"))), na.rm = TRUE))) %>%
        slice_max(max_abs_NES, n = 50, with_ties = FALSE) %>%
        mutate(Row_Label = paste0(SYMBOL, " (", GENENAME, ")"))

# 3. Matrix für pheatmap extrahieren
matrix_data <- heatmap_data %>%
        select(starts_with("NES_")) %>%
        as.matrix()

rownames(matrix_data) <- heatmap_data$Row_Label
colnames(matrix_data) <- gsub("NES_", "", colnames(matrix_data))

# 4. Plotten (Farbskala passt jetzt perfekt für alle Spalten von -3 bis +3)
pheatmap(
        na.omit(matrix_data),   # Löscht Zeilen mit NAs vor dem Plotten
        color = colorRampPalette(c("blue", "white", "red"))(50), 
        fontsize_row = 9,
        main = "Survival & EMT Top absolute normalized NES values, FDR < 0.05"
)

plot(msVIPER_ACRG_ACRG$EMT)


# 1. Gemeinsame NES-Werte extrahieren
msA <- MSVIPER_EMT_complist$EMT_vs_other
msB <- MSVIPER_EMT_complist$tumor_vs_normal
A <- msA$es$nes[intersect(names(msA$es$nes), names(msB$es$nes))]
B <- msB$es$nes[names(A)]
# 2. Korrelation berechnen
corAB <- cor(A, B, method = "spearman")
ggplot(data.frame(A, B), aes(x = A, y = B)) +
        geom_point(alpha = 0.5, color = "darkblue") +
        geom_smooth(method = "lm", color = "red", se = FALSE) +
        annotate("text", x = min(A) + 1, y = max(B) - 1, 
                 label = paste("Spearman's cor =", round(corAB, 2)), 
                 color = "red", fontface = "bold", size = 5) +
        labs(x = "msA: EMTvsOthers (NES)", y = "Tumor vs Normal ACRG (NES)",
             title = "ACRG Korrelation Tumor_Normal vs. EMT") +
        theme_minimal()

