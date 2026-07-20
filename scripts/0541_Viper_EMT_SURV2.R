dsetSing2N200 <- readRDS("other_cohorts/GSE15459_17042026_dset.rds")


#-------------------------------Survival Signatur Singapore--------
# bereits in msSurvival.RDS enthalten --> hier laden readRDS("msViperResults/msSurvival.RDS")
library(Biobase)

cox_resultsSing2N200 <- t(apply(
        exprs(dsetSing2N200), 
        1, 
        run_gene_cox, 
        surv_data = pData(dsetSing2N200),
        time_col = "os_mo",
        event_col = "os_event",
        confounders = c("age_surgery", "gender", "ajcc_stage")
))
library(dplyr)
cox_singN200 <- as.data.frame(cox_resultsSing2N200)%>%
        mutate (adj.P.Val = p.adjust(P, method = "BH"))%>%
        arrange(adj.P.Val)
# extrahiere Z-Scores
cox_Z_Sing2N200 <- cox_singN200$Z
names(cox_Z_Sing2N200) <- rownames(cox_singN200)
#Viper anwenden
library(viper)
cox_viper_Sing2N200 <- msviper(ges = cox_Z_Sing2N200, 
                             regulon = regT, 
                             ges.filter = FALSE)
plot(cox_viper_Sing2N200)

#----------------GC Classifier --> ACRG Klassififizierung für Singapore N200----

library(GCclassifier)
exprSing2N200 <-exprs(dsetSing2N200)
min(exprSing2N200[exprSing2N200<0])
exprSing2N200[exprSing2N200<0] <- 0
SingN200 <- classifyGC(
        Expr = exprSing2N200,           # Dein TCGA ExpressionSet
        method = "ACRG",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL")

dsetSing2N200$subtypeACRG <- SingN200$subtype
#rm(exprSing2N200, SingN200)
pData(dsetSing2N200)$subtypeACRG[pData(dsetSing2N200)$subtypeACRG == "MSS/EMT"] <- "EMT"
table(pData(dsetSing2N200)$subtypeACRG)
plot_cohort_mds(dsetSing2N200,
                "subtypeACRG", "bottomright")

SingN200 <- classifyGC(
        Expr = exprSing2N200,           # Dein TCGA ExpressionSet
        method = "TCGA",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL")
sum(!is.na(SingN200$subtype))
table(SingN200$subtype, )
dsetSing2N200$subtypeTCGA <- SingN200$subtype
table(dsetSing2N200$subtypeACRG, dsetSing2N200$subtypeTCGA, useNA = "ifany")

#-------------------------------------------------------------------------------
#               EMT Signatur für Singapore Dset berechnen
#-------------------------------------------------------------------------------
# 1. Alle Subtypen holen und die "others" über setdiff bestimmen
others_groups_S2 <- setdiff(unique(pData(dsetSing2N200)$subtypeACRG), "EMT")

# 2. Signatur & Z-Scores (mit dem Vektor 'others_groups_S2')
sigEMTSing2N200 <- rowTtest(dsetSing2N200, "subtypeACRG", "EMT", others_groups_S2)
sigEMTSing2N200 <- (qnorm(sigEMTSing2N200$p.value/2, lower.tail = FALSE) * 
                            sign(sigEMTSing2N200$statistic))[, 1]

# 3. Nullmodell (Permutationen)
nmEMTSing2N200 <- ttestNull(dsetSing2N200, "subtypeACRG", "EMT", others_groups_S2, 
                            per = 1000)

# 4. msVIPER Analysen (msSing2N200EMT für das Netzwerk)
msSing2N200EMT_regT <- msviper(sigEMTSing2N200, regT, nmEMTSing2N200)
summary(msSing2N200EMT_regT)
plot(msSing2N200EMT_regT)


#-------------------------------------------------------------------------------
#               EMT Signatur der Datensätze kombinieren
#-------------------------------------------------------------------------------
# 1. Stichprobengrößen als benannten Vektor definieren (Reihenfolge muss zur Liste passen)
cohort_sizes <- c(ACRG = 300, TCGA = 499, Yonsei2 = 433, Singapore2 = 200)

# 2. Ihre msVIPER-Objekte in einer benannten Liste sammeln
# (Ersetzen Sie die Platzhalter msACRG_EMT etc. durch Ihre echten Objektnamen)
msEMT_viper_plots <- list(
        ACRG       = msVIPER_Init_EMT$EMT_ACRG, 
        TCGA       = msVIPER_Init_EMT$EMT_TCGA,
        Yonsei2    = msYonsei2EMT_regT, 
        Singapore2 = msSing2N200EMT_regT
        )
saveRDS(msEMT_viper_plots, "msViperResults/msEMT.RDS")

# 3. Meta-Analyse ausführen
EMT_meta_results <- combine_msviper_stouffer_strict(msEMT_viper_plots, cohort_sizes)

# 4. Top kombinierte Master Regulatoren ansehen
head(EMT_meta_results, 30)
View(EMT_meta_results)
msSurvival_viper_plots <- list(
         ACRG = msVIPER_Init_EMT$Surv_ACRG,
         TCGA = msVIPER_Init_EMT$Surv_TCGA,
         Yonsei2 = msVIPER_Init_EMT$Surv_Yon2,
         Singapore2 = cox_viper_Sing2N200
        )
saveRDS(msSurvival_viper_plots, "msViperResults/msSurvival.RDS")

msSurvival_viper_plots <- readRDS("msViperResults/msSurvival.RDS")

Surv_meta_results <- combine_msviper_stouffer_strict(msSurvival_viper_plots, cohort_sizes, 
                                                     min_cohorts = 3)
head(Surv_meta_results)
View(Surv_meta_results)
head(Surv_meta_results, 30)
head(EMT_meta_results)

library(dplyr)
library(ggplot2)
library(ggrepel)

#------------------------Meta-Analyse EMT und Survival--------------------------
# 1. Wir holen uns aus JEDER Tabelle gezielt NUR das Gen (MR) und den echten Stouffer_NES 
# und benennen ihn direkt im select() eindeutig um.
emt_clean  <- EMT_meta_results  %>% select(MR, EMT_NES = Stouffer_NES)

# 2. Jetzt joinen wir die beiden perfekt vorbereiteten Tabellen.
# final_meta enthält jetzt GARANTIERT genau 3 Spalten: MR, EMT_NES und Surv_NES!
final_meta <- inner_join(emt_clean, surv_clean, by = "MR")

# 3. Biologische Rolle und den kombinierten Score berechnen
final_meta <- final_meta %>%
        mutate(Role = case_when(
                EMT_NES > 0 & Surv_NES > 0 ~ "High-Risk EMT Driver",
                EMT_NES < 0 & Surv_NES < 0 ~ "Protective Keeper",
                TRUE                       ~ "Andere"
        )) %>%
        mutate(Combined_Score = EMT_NES * Surv_NES) %>% 
        arrange(desc(Combined_Score))

# 4. Top 10 Risiko-Treiber UND Top 10 Protektoren für die Beschriftung extrahieren
top_drivers <- final_meta %>% 
        filter(Role == "High-Risk EMT Driver") %>% 
        head(10)

top_protectors <- final_meta %>% 
        filter(Role == "Protective Keeper") %>% 
        head(10)

# Beide Listen zu einem gemeinsamen Label-Objekt zusammenführen
top_labels <- bind_rows(top_drivers, top_protectors)

# --- JETZT DER KORREKTE GGPLOT ---
ggplot(final_meta, aes(x = EMT_NES, y = Surv_NES, color = Role)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
        geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
        geom_point(alpha = 0.6, size = 1.8) +
        geom_text_repel(data = top_labels, aes(label = MR), 
                        color = "black", size = 3.5, fontface = "bold", box.padding = 0.3) +
        scale_color_manual(values = c(
                "High-Risk EMT Driver" = "firebrick",
                "Protective Keeper"    = "dodgerblue4",
                "Andere"               = "gray80"
        )) +
        theme_minimal() +
        labs(
                title = "Combined Master Regulators EMT - Survival (Meta-Analyse)",
                subtitle = "4 cohorts: ACRG N=300, TCGA N = 499, Singapore N = 200, Yonsei N = 433",
                x = "EMT-Activity (Stouffer NES)",
                y = "OS Cox Regression (Stouffer NES)",
                color = "category"
        )
View(final_meta)
head(final_meta, 50)
#-------------------------------------------------------------------------------
#------------CIN Signatur-------------------------------------------------------
# 1. Alle Subtypen holen und die "others" über setdiff bestimmen
others_groups_S2 <- setdiff(unique(pData(dsetSing2N200)$subtypeTCGA), "CIN")

# 2. Signatur & Z-Scores (mit dem Vektor 'others_groups_S2')
sigCINSing2N200 <- rowTtest(dsetSing2N200, "subtypeTCGA", "CIN", others_groups_S2)
sigCINSing2N200 <- (qnorm(sigCINSing2N200$p.value/2, lower.tail = FALSE) * 
                            sign(sigCINSing2N200$statistic))[, 1]

# 3. Nullmodell (Permutationen)
nmCINSing2N200 <- ttestNull(dsetSing2N200, "subtypeTCGA", "CIN", others_groups_S2, 
                            per = 1000)

# 4. msVIPER Analysen (msSing2N200CIN für das Netzwerk)
msSing2N200CIN_regT <- msviper(sigCINSing2N200, regT, nmCINSing2N200)
summary(msSing2N200CIN_regT)
plot(msSing2N200CIN_regT)
rm(nmCINSing2N200)

# für Yonsei 2
# 1. Alle Subtypen holen und die "others" über setdiff bestimmen
others_groups_Y2 <- setdiff(unique(pData(dsetYonsei2)$subtypeTCGA), "CIN")

# 2. Signatur & Z-Scores (mit dem Vektor 'others_groups_Y2')
sigCINYonsei2 <- rowTtest(dsetYonsei2, "subtypeTCGA", "CIN", others_groups_Y2)
sigCINYonsei2 <- (qnorm(sigCINYonsei2$p.value/2, lower.tail = FALSE) * 
                          sign(sigCINYonsei2$statistic))[, 1]

# 3. Nullmodell (Permutationen)
nmCINYonsei2 <- ttestNull(dsetYonsei2, "subtypeTCGA", "CIN", others_groups_Y2, 
                          per = 1000)

# 4. msVIPER Analysen (msYonsei2CIN für das Netzwerk)
msYonsei2CIN_regT <- msviper(sigCINYonsei2, regT, nmCINYonsei2)
summary(msYonsei2CIN_regT)
plot(msYonsei2CIN_regT)
rm(nmCINYonsei2)


#-------------Vergleich der CIN Signaturen mit Stouffer-------------------------
msCIN_viper_plots <- list(
        ACRG       = msVIPER_ACRG_TCGA$CIN, 
        TCGA       = msVIPER_TCGA_TCGA$CIN,
        Yonsei2    = msYonsei2CIN_regT, 
        Singapore2 = msSing2N200CIN_regT
)
cohort_sizes
saveRDS(msmsCIN_viper_plots, "msViperResults/msCIN.rds")
msCIN_viper_plots <- readRDS("msViperResults/msCIN.rds")
msSurvival_viper_plots$
msCIN_viper_plots$
meta_CIN_results <- combine_msviper_stouffer_strict(msCIN_viper_plots, 
                                                    cohort_sizes, min_cohorts =3)

View(Surv_meta_results)
library(dplyr)
cin_clean <- meta_CIN_results%>% select(MR, CIN_NES = Stouffer_NES)
surv_clean <- Surv_meta_results %>% select(MR, Surv_NES = Stouffer_NES)
# 2. Jetzt joinen wir die beiden perfekt vorbereiteten Tabellen.
# final_meta enthält jetzt GARANTIERT genau 3 Spalten: MR, EMT_NES und Surv_NES!
final_meta <- inner_join(cin_clean, surv_clean, by = "MR")
View(final_meta)
# 3. Biologische Rolle und den kombinierten Score berechnen
final_meta <- final_meta %>%
        mutate(Role = case_when(
                CIN_NES > 0 & Surv_NES > 0 ~ "High-Risk CIN Driver",
                CIN_NES < 0 & Surv_NES < 0 ~ "Protective Keeper",
                TRUE                       ~ "Andere"
        )) %>%
        mutate(Combined_Score = CIN_NES * Surv_NES) %>% 
        arrange(desc(Combined_Score))

# 4. Top 10 Risiko-Treiber UND Top 10 Protektoren für die Beschriftung extrahieren
top_drivers <- final_meta %>% 
        filter(Role == "High-Risk CIN Driver") %>% 
        head(10)

top_protectors <- final_meta %>% 
        filter(Role == "Protective Keeper") %>% 
        head(10)

# Beide Listen zu einem gemeinsamen Label-Objekt zusammenführen
top_labels <- bind_rows(top_drivers, top_protectors)
library(ggplot2)

# --- JETZT DER KORREKTE GGPLOT ---
ggplot(final_meta, aes(x = CIN_NES, y = Surv_NES, color = Role)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
        geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
        geom_point(alpha = 0.6, size = 1.8) +
        geom_text_repel(data = top_labels, aes(label = MR), 
                        color = "black", size = 3.5, fontface = "bold", box.padding = 0.3) +
        scale_color_manual(values = c(
                "High-Risk CIN Driver" = "firebrick",
                "Protective Keeper"    = "dodgerblue4",
                "Andere"               = "gray80"
        )) +
        theme_minimal() +
        labs(
                title = "Combined Master Regulators CIN - Survival (Meta-Analyse)",
                subtitle = "4 cohorts: ACRG N=300, TCGA N = 499, Singapore N = 200, Yonsei N = 433",
                x = "CIN-Activity (Stouffer NES)",
                y = "OS Cox Regression (Stouffer NES)",
                color = "category"
        )
View(final_meta)
head(final_meta, 50)


#













#-----------------Noch nicht gestartet------------------------------------------
# Generisch die TCGA Signaturen für yonsei und Singapore 2 berechnen------------
#------------- ms Viper TCGA----------------------------------------------------
subtypes <- c("MSI", "EBV", "CIN", "GS")
library(viper)
msVIPER_Yonsei2_TCGA <- lapply(subtypes, function(st) {
        # Kontrollgruppe: Alle Subtypen außer dem aktuellen
        others <- setdiff(subtypes, st)
        # Signatur berechnen
        sig <- rowTtest(dsetYonsei2, "subtypeTCGA", st, others)
        print(others)
        sig_vector <- (qnorm(sig$p.value/2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
        # Nullmodell berechnen (hier mit 1000 Iterationen für besseren FDR)
        nm <- ttestNull(dsetYonsei2, "subtypeTCGA", st, others, per = 1000)
        # msVIPER Lauf
        ms <- msviper(sig_vector, regT, nm)
        return(ms)
})
names(msVIPER_Yonsei2_TCGA) <- subtypes
msVIPER_Yonsei2_TCGA <- lapply(msVIPER_Yonsei2_TCGA, function(x) {
        x$nullmodel <- NULL
        x
})
summary(msVIPER_Yonsei2_TCGA$GS)
saveRDS(msVIPER_Yonsei2_TCGA, "msViperResults/msVIPER_Yonsei2_TCGA.rds")


#---------Singapore-------------------------------------------------------------
dsetSing2N200c <- dsetSing2N200[,!is.na(dsetSing2N200$subtypeTCGA)]

subtypes <- c("MSI", "CIN", "GS")

msVIPER_Sing2_TCGA <- lapply(subtypes, function(st) {
        # Kontrollgruppe: Alle Subtypen außer dem aktuellen
        others <- setdiff(subtypes, st)
        # Signatur berechnen
        print(others)
        sig <- rowTtest(dsetSing2N200, "subtypeTCGA", st, others)
        sig_vector <- (qnorm(sig$p.value/2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
        # Nullmodell berechnen (hier mit 1000 Iterationen für besseren FDR)
        nm <- ttestNull(dsetSing2N200, "subtypeTCGA", st, others, per = 1000)
        # msVIPER Lauf
        ms <- msviper(sig_vector, regT, nm)
        return(ms)
})
names(msVIPER_Sing2_TCGA) <- subtypes

msVIPER_Sing2_TCGA <- lapply(msVIPER_Sing2_TCGA, function(x) {
        x$nullmodel <- NULL
        x
})
saveRDS(msVIPER_Sing2_TCGA, "msViperResults/msVIPER_Sing2_TCGA.RDS")
summary(msVIPER_Sing2_TCGA$GS)
#-------------------------------------------------------------------------------
#load("msVIPER_full_objects.RData")
msVIPER_TCGA_ACRG <- lapply(msVIPER_TCGA_ACRG, function(x) {
        x$nullmodel <- NULL
        x
})
msVIPER_TCGA_TCGA <- lapply(msVIPER_TCGA_TCGA, function(x) {
        x$nullmodel <- NULL
        x
})
msVIPER_ACRG_TCGA <- lapply(msVIPER_ACRG_TCGA, function(x) {
        x$nullmodel <- NULL
        x
})
msVIPER_ACRG_ACRG <- lapply(msVIPER_ACRG_ACRG, function(x) {
        x$nullmodel <- NULL
        x
})
msmsCIN_viper_plots  <- lapply(msmsCIN_viper_plots , function(x) {
        x$nullmodel <- NULL
        x
})


saveRDS(msVIPER_TCGA_TCGA, "msViperResults/msVIPER_TCGA_TCGA.RDS")
saveRDS(msVIPER_ACRG_TCGA, "msViperResults/msVIPER_ACRG_TCGA.RDS")
saveRDS(msVIPER_ACRG_ACRG, "msViperResults/msVIPER_ACRG_ACRG.RDS")
saveRDS(msVIPER_TCGA_ACRG, "msViperResults/msVIPER_TCGA_ACRG.RDS")










##------------------------Cox Analyse für CIN--------------------------------
library(Biobase)
dsetT <- readRDS("TCGA_DSET_CLEAN.rds")
dsetT_CIN <- dsetT[, dsetT$subtypeTCGA=="CIN"]
cox_results_TCGA_CIN2 <- run_cox_analysis(dsetT, 
                                         confounders = c("AGE", "SEX", "AJCC"),
                                                         #"subtypeTCGA"),
                                         time_col = "OS_MONTHS", 
                                         event_col = "OS_STATUS")
#Viper anwenden
library(viper)
library(dplyr)
cox_viper_TCGA_CIN2 <- msviper(ges = cox_results_TCGA_CIN2$z_scores, 
                               regulon = regT, 
                               ges.filter = FALSE)


CIN_checklist <- list(CINTCGA = msVIPER_TCGA_TCGA$CIN,
                      CINACRG = msVIPER_Yonsei2_TCGA$CIN,
                      survCIN = cox_viper_TCGA_CIN,
                      survCIN2 = cox_viper_TCGA_CIN2,
                      survAllg = msVIPER_Init_EMT$Surv_TCGA
                    )

CIN_check <- compare_msviper_results_complete(CIN_checklist)
library(dplyr)

CIN_check <- CIN_check %>%
        # 1. Durchschnitts-Scores berechnen
        mutate(
                Score1 = (Rank_CINTCGA + Rank_CINACRG + 2*Rank_survCIN) / 3,
                Score2 = (Rank_CINTCGA + Rank_CINACRG + 2*Rank_survCIN2) / 3,
                Score3 = (Rank_CINTCGA + Rank_CINACRG + 2*Rank_survAllg) / 3,
        ) %>%
        # 2. Aus den Scores wieder Ränge machen
        mutate(
                Final_Rank1_CINOnly = min_rank(Score1),
                Final_Rank2_Conf = min_rank(Score2),
                Final_Rank3_All = min_rank(Score3)
        )%>%
        arrange(Final_Rank2_Conf)

View(CIN_check)
#
cor(CIN_check$NES_survCIN, CIN_check$NES_survAllg, use = "complete.obs", method = "pearson")
cor(CIN_check$NES_survCIN, CIN_check$NES_survCIN2, use = "complete.obs", method = "pearson")
cor(CIN_check$NES_survCIN, CIN_check$NES_survCIN2, use = "complete.obs", method = "pearson")

cor(CIN_check$Final_Rank1_CINOnly, CIN_check$Final_Rank2_Conf, use = "complete.obs", method = "pearson")
cor(CIN_check$Final_Rank1_CINOnly, CIN_check$Final_Rank3_All, use = "complete.obs", method = "pearson")
library(writexl)
write_xlsx(CIN_check, "msViperResults/CIN_check.xlsx")
library(readxl)
CIN_check <- read_xlsx("msViperResults/CIN_check.xlsx")
library(corrplot)
cor <- CIN_check  %>%select(NES_survCIN, NES_survCIN2, NES_survAllg) %>% cor(use = "complete.obs", method = "pearson")
round(cor,2)
corrplot(cor, method = "color", addCoef.col = "black", number.cex = 0.8, tl.cex = 0.8)
cor_rank <- CIN_check %>% filter (Max_FDR<0.05) %>%
        select(Final_Rank1_CINOnly, 
                                 Final_Rank2_Conf, 
                                 Final_Rank3_All) %>% 
                                cor(use = "complete.obs", method = "pearson")
round(cor,2)
round(cor_rank,3)
