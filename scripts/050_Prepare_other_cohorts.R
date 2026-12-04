#Load data for msVIPER analysis
dsetYonsei2 <- readRDS("data/other_cohorts/GSE84437_22052026_dset.rds")
dsetSing2 <- readRDS("data/other_cohorts/GSE15459_17042026_dset.rds")
#apply GC classifier to the datasets
# 1. BiocManager & remotes direkt installieren
install.packages(c("BiocManager", "remotes"))

# 2. Zuerst die Bioconductor-Abhängigkeiten von GCclassifier installieren
BiocManager::install(c("impute", "AnnotationDbi", "org.Hs.eg.db", "BiocStyle"))

# 3. Jetzt GCclassifier über BiocManager (oder remotes) von GitHub laden
# Required packages: run if not already installed
if(!requireNamespace('BiocManager')){
        install.packages('BiocManager')
}
if(!requireNamespace('devtools')){
        install.packages('devtools')
}

devtools::install_github("Ronlee12355/GCclassifier", build_vignettes = F)
install.packages("C:/Users/Admin/Downloads/GCclassifier-main", repos = NULL, type = "source")


library(GCclassifier)

#------GC-Classifier for Singapore 2 dataset (N = 192)
exprSing2 <-exprs(dsetSing2)
min(exprSing2[exprSing2<0])
exprSing2[exprSing2<0] <- 0
Sing2 <- classifyGC(
        Expr = exprSing2,           # Dein TCGA ExpressionSet
        method = "ACRG",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL")

dsetSing2$subtypeACRG <- Sing2$subtype

pData(dsetSing2)$subtypeACRG[pData(dsetSing2)$subtypeACRG == "MSS/EMT"] <- "EMT"
table(pData(dsetSing2)$subtypeACRG)
plot_cohort_mds(dsetSing2,
                "subtypeACRG", "bottomright")

Sing2 <- classifyGC(
        Expr = exprSing2,           # Dein TCGA ExpressionSet
        method = "TCGA",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL")
sum(!is.na(Sing2$subtype))
table(Sing2$subtype, useNA = "ifany")
tcga_cols <- c("CIN", "EBV", "GS", "MSI")
Sing2_TCGA <- Sing2 %>%
        mutate(across(all_of(tcga_cols), ~ as.numeric(sub("^<\\s*", "", .x)))) %>%
        mutate(
                subtype = tcga_cols[max.col(pick(all_of(tcga_cols)), ties.method = "first")]
        )

table(Sing2_TCGA$subtype, useNA = "ifany")
dsetSing2$subtypeTCGA <- Sing2_TCGA$subtype

table(dsetSing2$subtypeACRG, dsetSing2$subtypeTCGA, useNA = "ifany")
table(dsetSing2$subtypeACRG, Sing2$subtype, useNA = "ifany")
dim(exprSing2)
table(dsetSing2$subtypeTCGA, dsetSing2$subtype, useNA = "ifany")

dsetSing$subtypeTCGA <- dsetSing2$subtypeTCGA
table(dsetYonsei2)
plot_cohort_pca(dsetYon, "subtypeTCGA")
table(dsetT$subtypeTCGA, dsetT$subtypeCGS, useNA = "ifany")
saveRDS(dsetSing2, "data/other_cohorts/dsetSing2_GC_GSE15459.rds")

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

head(Yonsei2_tcga)

checkYon %>%filter(GS>0.4, is.na(subtypeTCGA), subtypeCGS == "CGS1")%>%select(subtypeTCGA, subtypeCGS, GS)
# 7. TCGA Ergebnisse prüfen und speichern
sum(!is.na(Yonsei2_tcga$subtype))
table(Yonsei2_tcga$subtype, useNA = "ifany")
tcga_cols <- c("CIN", "EBV", "GS", "MSI")
Yonsei2_tcga <- Yonsei2_tcga %>%
        mutate(across(all_of(tcga_cols), ~ as.numeric(sub("^<\\s*", "", .x)))) %>%
        mutate(
                subtype = tcga_cols[max.col(pick(all_of(tcga_cols)), ties.method = "first")]
        )

dsetYonsei2$subtypeTCGA <- Yonsei2_tcga$subtype
dsetYonsei2$subtypeTCGA <- dsetYonsei2$subtypeTCGA

table(dsetYonsei2$subtypeTCGA, useNA = "ifany")

# 8. Kreuztabellen zur Qualitätskontrolle
plot_cohort_mds(dsetYonsei2, "geo_accession", "Yonsei 2 MDS")
plot_cohort_pca(dsetYonsei2, "geo_accession", "Yonsei 2")
plot_cohort_pca(dsetYonsei2, "subtypeTCGA", "Yonsei 2")
table(dsetYonsei2$subtypeACRG, dsetYonsei2$subtypeTCGA, useNA = "ifany")
# 9. Datensatz als RDS speichern
saveRDS(dsetYonsei2, "data/other_cohorts/dsetYonsei2_GC_GSE84437.rds")
table(dsetYonsei2$geo_accession)

table(dsetYon$subtypeTCGA, useNA = "ifany")

