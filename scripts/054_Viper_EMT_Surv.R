dsetA <- readRDS("Input_ACRG_TCGA/ACRG_EXPR_META.rds")
regA <- readRDS("Input_ACRG_TCGA/ACRG_N300_TF_network.rds")

#-----------------------------------------------------------------
# Yonsei 2 Survival Signatur
#-----------------------------------------------------------------
dsetYonsei2 <- readRDS("other_cohorts/GSE84437_22052026_dset.rds")
cox_resultsYonsei2 <- t(apply(
        exprs(dsetYonsei2), 
        1, 
        run_gene_cox, 
        surv_data = pData(dsetYonsei2),
        time_col = "os_time_mo",
        event_col = "os_censor",
        confounders = c("age", "sex", "n_stage")
))
cox_Yonsei2 <- as.data.frame(cox_resultsYonsei2)%>%
        mutate (adj.P.Val = p.adjust(P, method = "BH"))%>%
        arrange(adj.P.Val)
# extrahiere Z-Scores
cox_Z_Yonsei2 <- cox_Yonsei2$Z
names(cox_Z_Yonsei2) <- rownames(cox_Yonsei2)
#Viper anwenden
cox_viper_Yonsei2 <- msviper(ges = cox_Z_Yonsei2, 
                          regulon = regT, 
                          ges.filter = FALSE)
plot(cox_viper_Yonsei2)
#-------------------------------------------------------------------------------
# ACRG Survival Signatur
#-------------------------------------------------------------------------------

cox_resultsACRG <- t(apply(
        exprs(dsetA), 
        1, 
        run_gene_cox, 
        surv_data = pData(dsetA),
        time_col = "OS_mo",
        event_col = "OS_STATUS",
        confounders = c("age", "gender", "ajcc_stage")
))

cox_ACRG <- as.data.frame(cox_resultsACRG)%>%
        mutate (adj.P.Val = p.adjust(P, method = "BH"))%>%
        arrange(adj.P.Val)
# extrahiere Z-Scores
cox_Z_ACRG <- cox_ACRG$Z
names(cox_Z_ACRG) <- rownames(cox_ACRG)
cox_viper_ACRG <- msviper(ges = cox_Z_ACRG, 
                          regulon = regA, 
                          ges.filter = FALSE)
#-------------------------------------------------------------------------------
# TCGA Survival Signaturen
#-------------------------------------------------------------------------------

cox_resultsTCGA <- t(apply(
        exprs(dsetT), 
        1, 
        run_gene_cox, 
        surv_data = metaT,
        time_col = "OS_MONTHS",
        event_col = "OS_STATUS",
        confounders = c("AGE", "SEX", "AJCC")
))
cox_TCGA <- as.data.frame(cox_resultsTCGA)%>%
        mutate (adj.P.Val = p.adjust(P, method = "BH"))%>%
        arrange(adj.P.Val)

# extrahiere Z-Scores
cox_Z_TCGA <- cox_TCGA$Z
names(cox_Z_TCGA) <- rownames(cox_TCGA)

#------------------------MS Viper auf Z-Scores der Gen-Cox-Regression-----------
# Eingang sind die Vektoren Z-Scores cox_Z_TCGA und cox_Z_ACRG
cox_viper_TCGA <- msviper(ges = cox_Z_TCGA, 
                          regulon = regT, 
                          ges.filter = FALSE)

#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# ----------------------------------------------------------------------
# Kohorte ACRG: EMT vs. others (via setdiff)
# ----------------------------------------------------------------------
# 1. Alle Subtypen holen und die "others" über setdiff bestimmen
others_groups <- setdiff(unique(pData(dsetA)$subtypeACRG), "EMT")

# 2. Signatur & Z-Scores (jetzt mit dem Vektor 'others_groups')
sigEMTACRG <- rowTtest(dsetA, "subtypeACRG", "EMT", others_groups)
sigEMTACRG <- (qnorm(sigEMTACRG$p.value/2, lower.tail = FALSE) * 
                       sign(sigEMTACRG$statistic))[, 1]

# 3. Nullmodell (Permutationen)
nmEMTACRG <- ttestNull(dsetA, "subtypeACRG", "EMT", others_groups, per = 1000)

# 4. msVIPER Analyse mit regS
msEMTACRG_regA <- msviper(sigEMTACRG, regA, nmEMTACRG)
msEMTACRG_regS <- msEMTACRG

#-----------------------------------------------------------------
# Yonsei 2 EMT Signatur - mit GC-Classifier
#-----------------------------------------------------------------
library(GCclassifier)
exprYonsei2 <-exprs(dsetYonsei2)
yonsei2A <- classifyGC(
        Expr = exprYonsei2,           # Dein TCGA ExpressionSet
        method = "ACRG",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL")

dsetYonsei2$subtypeACRG <- yonsei2A$subtype
rm(exprYonsei2, yonsei2A)
pData(dsetYonsei2)$subtypeACRG[pData(dsetYonsei2)$subtypeACRG == "MSS/EMT"] <- "EMT"
table(pData(dsetYonsei2)$subtypeACRG)
plot_cohort_mds(dsetYonsei2
                , "subtypeACRG")

yonsei2T <- classifyGC(
        Expr = exprYonsei2,           # Dein TCGA ExpressionSet
        method = "TCGA",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL")
sum(!is.na(yonsei2T$subtype))
table(yonsei2T$subtype)
# 1. Definiere die Spalten, die für das Maximum verglichen werden sollen
sub_cols <- c("CIN", "EBV", "GS", "MSI")
# 2. Finde den Index des Maximums pro Zeile und weise den Spaltennamen zu
#yonsei2T$subtype <- sub_cols[max.col(yonsei2T[, sub_cols], ties.method = "first")]
dsetYonsei2$subtypeTCGA <- yonsei2T$subtype
table(dsetYonsei2$subtypeACRG, dsetYonsei2$subtypeTCGA)
# ----------------------------------------------------------------------
# Kohorte Yonsei2: EMT vs. others (via setdiff)
# ----------------------------------------------------------------------

# 1. Alle Subtypen holen und die "others" über setdiff bestimmen
others_groups_Y2 <- setdiff(unique(pData(dsetYonsei2)$subtypeACRG), "EMT")

# 2. Signatur & Z-Scores (mit dem Vektor 'others_groups_Y2')
sigEMTYonsei2 <- rowTtest(dsetYonsei2, "subtypeACRG", "EMT", others_groups_Y2)
sigEMTYonsei2 <- (qnorm(sigEMTYonsei2$p.value/2, lower.tail = FALSE) * 
                          sign(sigEMTYonsei2$statistic))[, 1]

# 3. Nullmodell (Permutationen)
nmEMTYonsei2 <- ttestNull(dsetYonsei2, "subtypeACRG", "EMT", others_groups_Y2, 
                          per = 1000)

# 4. msVIPER Analysen (msYonsei2EMT für beide Netzwerke)
msYonsei2EMT_regT <- msviper(sigEMTYonsei2, regT, nmEMTYonsei2)

# ----------------------------------------------------------------------
# Kohorte ACRG: MSS/TP53pos + MSS/TP53neg  vs. MSI + EMT
# ----------------------------------------------------------------------

# 1. Signatur & Z-Scores für den direkten Vergleich
sigMSS <- rowTtest(dsetA, "subtypeACRG", c("MSS/TP53pos", "MSS/TP53neg"), 
                   c("MSI", "EMT"))

sigMSS <- (qnorm(sigMSS$p.value/2, lower.tail = FALSE) * 
                   sign(sigMSS$statistic))[, 1]

# 3. Nullmodell (Permutationen)
nmMSS <- ttestNull(dsetA, "subtypeACRG", c("MSS/TP53pos", "MSS/TP53neg"), 
                   c("MSI", "EMT"), per = 1000)

# 4. msVIPER Analyse mit regA und regS
msACRG_MSS <- msviper(sigMSS, regA, nmMSS)

# ----------------------------------------------------------------------
# xx
# ----------------------------------------------------------------------
#Einzelgen-Analyse. Diese Analyse muss für die Top-Liste generalisiert werden
# ZCCHC24 als Beispiel
ZCCHC24_var <- apply(exprs(dsetT), 1, var)["ZCCHC24"]
ZCCHC24_var
(exprs(dsetT["ZCCHC24",]))
mean(exprs(dsetT))
# 1. Werte extrahieren und sortieren
gene_exp <- sort(exprs(dsetT)["ZEB1", ])

# 2. Minimalistischer Linienplot
plot(gene_exp, 
     type = "l", 
     lwd = 2, 
     col = "darkblue",
     main = "ZCCHC24 Expressionsverlauf", 
     xlab = "Proben (sortiert)", 
     ylab = "Expression")

library(ggplot2)

# 1. Daten kombiniert vorbereiten
df_plot <- data.frame(
        Expression = exprs(dsetT)["ZEB1", ],
        Subtype    = as.character(pData(dsetT)$subtypeTCGA)
)

#library(ggplot2)
# 2. Plot: Zeichnet für jeden Subtyp den ansteigenden Verlauf (ECDF)
ggplot(df_plot, aes(x = Expression, color = Subtype)) +
        stat_ecdf(geom = "line", linewidth = 1) +
        theme_minimal() +
        labs(title = "ZCCHC24 Verlauf nach TCGA-Subtypen", x = "Expression", y = "Kumulativer Anteil")

boxplot(df_plot$Expression ~ df_plot$Subtype, 
        main = "ZCCHC24 Expression nach TCGA-Subtypen", 
        xlab = "TCGA Subtyp", 
        ylab = "Expression", 
        col = "lightblue")

exprs(dsetSing2N200["ZCCHC24",])
exprs(dsetYonsei2["ZCCHC24",])
