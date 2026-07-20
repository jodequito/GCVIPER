#Load data for msVIPER analysis
dsetYonsei2 <- readRDS("other_cohorts/GSE84437_22052026_dset.rds")
dsetSing2 <- readRDS("other_cohorts/GSE15459_17042026_dset.rds")
#apply GC classifier to the datasets
library(GCclassifier)

#------GC-Classifier for Singapore 2 dataset (N = 192)
exprSing2 <-exprs(dsetSing2)
dim(metaSing)
min(exprSing2[exprSing2<0])
exprSing2[exprSing2<0] <- 0
Sing2 <- classifyGC(
        Expr = exprSing2,           # Dein TCGA ExpressionSet
        method = "ACRG",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL")

dsetSing2$subtypeACRG <- Sing2$subtype
pData(dsetSing2)$subtypeACRG[pData(dsetSing2)$subtypeACRG == "MSS/EMT"] <- "EMT"
table(pData(dsetSing2)$subtypeACRG)
plot_cohort_mds(dsetSing2N200,
                "subtypeACRG", "bottomright")

Sing2 <- classifyGC(
        Expr = exprSing2,           # Dein TCGA ExpressionSet
        method = "TCGA",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL")
sum(!is.na(Sing2$subtype))
table(Sing2$subtype, useNA = "ifany")
dsetSing2$subtypeTCGA <- Sing2$subtype
table(dsetSing2$subtypeACRG, dsetSing2$subtypeTCGA, useNA = "ifany")
dim(exprSing2)
table(dsetSing2$subtypeTCGA, dsetSing2$subtype)

saveRDS(dsetSing2, "other_cohorts/dsetSing2_GC_GSE15459.rds")

# GC Classifier for Yonsei 2------------------------------------
# 1. Expressionsmatrix extrahieren und Dimensionen prüfen
exprYonsei2 <- exprs(dsetYonsei2)
# Falls metaYonsei existiert, sonst weglassen
dim(exprYonsei2)

# 2. Negative Werte auf 0 setzen (falls zutreffend)

# 3. ACRG Klassifikation durchführen
Yonsei2 <- classifyGC(
        Expr = exprYonsei2,          # Dein Yonsei ExpressionSet
        method = "ACRG",             # Subtyp-System der ACRG
        idType = "SYMBOL")

# 4. ACRG Subtypen im Datensatz speichern und bereinigen
dsetYonsei2$subtypeACRG <- Yonsei2$subtype
pData(dsetYonsei2)$subtypeACRG[pData(dsetYonsei2)$subtypeACRG == "MSS/EMT"] <- "EMT"
table(pData(dsetYonsei2)$subtypeACRG, useNA = "ifany")

# 5. MDS Plot für Yonsei erstellen
plot_cohort_mds(dsetYonsei2, "subtypeACRG", "bottomright")

# 6. TCGA Klassifikation durchführen
Yonsei2_tcga <- classifyGC(
        Expr = exprYonsei2,          # Dein Yonsei ExpressionSet
        method = "TCGA",             # Subtyp-System von TCGA
        idType = "SYMBOL")

# 7. TCGA Ergebnisse prüfen und speichern
sum(!is.na(Yonsei2_tcga$subtype))
table(Yonsei2_tcga$subtype, useNA = "ifany")
dsetYonsei2$subtypeTCGA <- Yonsei2_tcga$subtype

# 8. Kreuztabellen zur Qualitätskontrolle
table(dsetYonsei2$subtypeACRG, dsetYonsei2$subtypeTCGA, useNA = "ifany")
table(dsetYonsei2$subtypeTCGA, Yonsei2_tcga$subtype) # Validierung der Zuweisung
# 9. Datensatz als RDS speichern
saveRDS(dsetYonsei2, "other_cohorts/dsetYonsei2_GC_GSE84437.rds")



