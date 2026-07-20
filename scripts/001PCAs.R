
metaShanxi <- pData(dsetShanxi)

library(Biobase)
dsetA <- readRDS("ACRG_EXPR_META_plusnormals.rds")
metaA <- pData(dsetA)
pca_res <- prcomp(t(exprs(dsetA)), center = TRUE, scale. = TRUE)

# as.character() holt den echten Namen jeder einzelnen Probe, bevor "control" eingesetzt wird
grp <- as.factor(ifelse(is.na(dsetA$subtypeACRG), "control", as.character(dsetA$subtypeACRG)))
plot(pca_res$x[, 1:2], col = as.numeric(grp), pch = 19, xlab = "PC1", ylab = "PC2")
legend("bottomright", legend = levels(grp), col = 1:nlevels(grp), pch = 19)

plot(pca_res$x[, c(1, 2)], col = as.numeric(grp), pch = 19, xlab = "PC1", ylab = "PC2")
legend("bottomright", legend = levels(grp), col = 1:nlevels(grp), pch = 19)

library(limma)

# 1. NA-Werte im Vektor durch "control" ersetzen
grp <- as.factor(ifelse(is.na(dsetA$subtypeACRG), "control", as.character(dsetA$subtypeACRG)))
# 2. Ein einziger Befehl für Berechnung und "fancy" Visualisierung
# limma erwartet Gene in den Zeilen, daher ist kein t() nötig!
plotMDS(dsetA, 
        gene.selection = "common",    # Erzwingt die exakte PCA-Berechnung
        dim.plot = c(1, 2),           # PC1 auf X-Achse, PC3 auf Y-Achse
        col = as.numeric(grp),        # Farben nach Subtyp
        pch = 19,                     # Solide Punkte als Symbol
        main = "Limma PCA (PC1 vs PC3) - ACRG")
# Legende hinzufügen
legend("bottomright", legend = levels(grp), col = 1:nlevels(grp), pch = 19)
library(viper)
regA <- readRDS("TF_network_ACRG.rds")
vpresACRG <- viper(eset = exprs(dsetA), regulon = regA)
plotMDS(vpresACRG, 
        gene.selection = "common",    # Erzwingt die exakte PCA-Berechnung
        dim.plot = c(1, 2),           # PC1 auf X-Achse, PC3 auf Y-Achse
        col = as.numeric(grp),        # Farben nach Subtyp
        pch = 19,                     # Solide Punkte als Symbol
        main = "Limma PCA (PC1 vs PC2) - Viper-Protein-Activity")



#--------Jonsei--------------------------
table(dsetJonsei$sample_type)

dsetJonsei <- readRDS("other_cohorts/GSE13861_10052026_dset.rds")
metaJonsei <- pData(dsetJonsei)
st <- as.factor(dsetJonsei$sample_type)
LaurenJonsei <- as.factor(ifelse(dsetJonsei$sample_type == "normal", "control", as.character(dsetJonsei$lauren)))
plotMDS(dsetJonsei, 
        gene.selection = "common",    # Erzwingt die exakte PCA-Berechnung
        dim.plot = c(1, 2),           # PC1 auf X-Achse, PC3 auf Y-Achse
        col = as.numeric(LaurenJonsei),        # Farben nach Subtyp
        pch = 19,                     # Solide Punkte als Symbol
        main = "Jonsei - ")
legend("topright", legend = levels(LaurenJonsei), col = 1:nlevels(st), pch = 19)


#-------------------- Shanxi Dataset-------------------------------------------
dsetShanxi <- readRDS("other_cohorts/GSE29272_17042026_dset.rds")
table(dsetShanxi$sample_type)
st <- as.factor(dsetJonsei$sample_type)
LaurenJonsei <- as.factor(ifelse(dsetJonsei$sample_type == "normal", "control", as.character(dsetJonsei$lauren)))
plotMDS(dsetJonsei, 
        gene.selection = "common",    # Erzwingt die exakte PCA-Berechnung
        dim.plot = c(1, 2),           # PC1 auf X-Achse, PC3 auf Y-Achse
        col = as.numeric(LaurenJonsei),        # Farben nach Subtyp
        pch = 19,                     # Solide Punkte als Symbol
        main = "Jonsei - ")
legend("topright", legend = levels(LaurenJonsei), col = 1:nlevels(st), pch = 19)


