#Todos
#1 Kohortenvergleich Table 1)
# Sex, Age, AJCC, Medianes Überleben, Kaplan Meier, MLH1
#2 GC Classifier Anwenden
#3 Kaplan-Meier Plot TCGA-Kohorte
source("00_Generic_functions.R")
#-------------dset laden und metaA / metaT generieren-------------------------------
dsetA <- readRDS("ACRG_EXPR_META.rds")
metaA <- pData(dsetA)
table(metaA$WHO, metaA$lauren)
dsetT <- readRDS("TCGA_DSET_CLEAN.rds")
metaT <- pData(dsetT)

#--------------------Comparison-DF "compareAT" bindrow TCGA-ACRG Klinikdaten erstellen------
compareT <- metaT%>%
        select(Sample = SAMPLE_ID, Age = AGE, Sex = SEX, AJCC = AJCC, 
               OS_Status = OS_STATUS, OS_Months = OS_MONTHS, 
               Lauren = LAUREN, Histology = Histo,
               Subtyp = Gastric_classification, 
               Location = LOCATION_GROUP)%>%
        mutate (Cohort = "TCGA")%>%
        mutate (AJCC = gsub("STAGE ", "", AJCC))

compareA <- metaA%>%
        select(Sample = tumor_id, Age = age, Sex = gender, AJCC = ajcc_stage,
               OS_Status = OS_STATUS, OS_Months = OS_mo,
               Lauren = lauren, Histology = histology, 
               Subtyp = mol_subtype,
               Location = primary_location)%>%
        mutate (Cohort = "ACRG")%>%
        mutate(Sex = case_when (
                grepl("M", Sex, ignore.case = TRUE) ~ "Male",
                grepl("F", Sex, ignore.case = TRUE) ~ "Female"
               ))%>%
        mutate(Histology = case_when(
                        grepl("signet", Histology, ignore.case = TRUE)    ~ "signet ring",
                        grepl("mucinous", Histology, ignore.case = TRUE)  ~ "mucinous",
                        grepl("Papillary", Histology, ignore.case = TRUE) ~ "papillary",
                        grepl("Tubular", Histology, ignore.case = TRUE)   ~ "tubular",
                        grepl("intestinal", Histology, ignore.case = TRUE)~ "intestinal",
                        grepl("diffuse", Histology, ignore.case = TRUE)   ~ "diffuse",
                        TRUE                                         ~ "nos"  # Alles andere oder NA
                ))%>%
        mutate(Lauren = case_when(
                grepl("mixed", Lauren, ignore.case = TRUE)      ~ "GAC Mixed",
                grepl("intestinal", Lauren, ignore.case = TRUE) ~ "GAC Intestinal",
                grepl("diffuse", Lauren, ignore.case = TRUE)    ~ "GAC Diffuse",
                TRUE                                            ~ "GAC NOS"
        ))%>%
        mutate(Location = case_when(
                # Antrum wird zu Antrum & Pylorus
                grepl("antrum", Location, ignore.case = TRUE) ~ "Antrum & Pylorus",
                
                # Body (Corpus) wird zu Fundus & Corpus
                grepl("body", Location, ignore.case = TRUE)   ~ "Fundus & Corpus",
                
                # Cardia wird zu Cardia
                grepl("cardia", Location, ignore.case = TRUE) ~ "Cardia",
                
                # Whole (Ganze Magen) oder andere unspezifische Begriffe
                grepl("whole", Location, ignore.case = TRUE)  ~ "Stomach unspecified",
                
                # Fallback für alles andere (NAs oder leere Felder)
                TRUE                                          ~ "Stomach unspecified"
        ))

compareAT <-compareT%>%bind_rows(compareA)
compareAT$Surv_obj <- Surv(compareAT$OS_Months, compareAT$OS_Status)

#---------------------Table 1 für "compareAT" generieren mit GT-Summary-------------------------
colnames(compareAT)
compareAT %>%
        dplyr::select(Age, Sex, AJCC, Lauren, Histology, Location, Cohort) %>%
        tbl_summary(
                by = Cohort,
                statistic = list(
                        all_continuous() ~ "{mean} (±{sd})", 
                        all_categorical() ~ "{n} ({p}%)"
                )
        ) %>%
        add_overall(last = FALSE) %>%
        bold_labels() %>%
        modify_header(
                all_stat_cols() ~ "**{level}**  \nN = {n} ({style_percent(p)}%)"
        )%>% as_flex_table()


#------------------------Survival und Kaplan Meier Chart für die Kohorten------- 

plot_km(compareAT, "OS_Months", "OS_Status", "Cohort")
compareAT$Coh_Subtyp <- paste(compareAT$Cohort, compareAT$Subtyp)

Subtype_comparison1 <- cox_adj(compareAT%>%filter(Cohort == "TCGA"), 
                                 c("subtypeTCGA", "Lauren", "Histology"), 
                                 c("AJCC", "Age", "Sex"))
create_cox_summary_table(Subtype_comparison1)
render_cox_table(Subtype_comparison1)
plot_forest4(Subtype_comparison1, sort_by = "hr")
#---------------Table 1 advanced mit medianem Überleben anzeigen und exportieren----------
# 1. Median berechnen und sicherstellen, dass er NUMERISCH ist
compareAT <- compareAT %>%
        group_by(Cohort) %>%
        mutate(Median_Val = as.numeric(summary(survfit(Surv_obj ~ 1))$table["median"])) %>%
        ungroup()
# 2. Die Tabelle mit erzwungenem Typ "continuous"
main_table <- compareAT %>%
        dplyr::select(Age, Sex, AJCC, Lauren, Histology, Location, Cohort, Median_Val) %>%
        tbl_summary(
                by = Cohort,
                missing = "no",
                type = list(Median_Val ~ "continuous"),
                statistic = list(
                        all_continuous() ~ "{mean} (±{sd})", 
                        # Zeigt den Wert nur an, wenn es nicht die Overall-Spalte ist
                        Median_Val ~ "{max}", 
                        all_categorical() ~ "{n} ({p}%)"
                ),
                label = list(Median_Val ~ "Median Survival (Months)")
        ) %>%
        add_overall(last = FALSE) %>%
        # Trick: Wir überschreiben den Wert in der Overall-Spalte für den Median_Val gezielt mit leer
        modify_table_body(
                ~ .x %>% mutate(stat_0 = ifelse(variable == "Median_Val", NA_character_, stat_0))
        ) %>%
        bold_labels()

main_table%>%as_flex_table()%>%save_as_docx(path = "Tables_comparison_ACRG_TCGA1.docx")


#--------------------------------------------------------------------------------
#-----------------GC Classifier--------------------------------------------------
# 1. Paket laden (Installation via GitHub falls nötig)
#if (!require("BiocManager", quietly = TRUE))
        install.packages("BiocManager")
#BiocManager::install(c("impute", "BiocStyle"))
#devtools::install_github("Ronlee12355/GCclassifier")
source("00_Generic_functions.R")
dsetT <- readRDS("TCGA_DSET_CLEAN.rds")
dsetA <- readRDS("ACRG_EXPR_META.rds")

library(GCclassifier)

# ------------Classifier with TCGA_System---------------------------------------
ACRG <- exprs(dsetA)
ACRG_T <- classifyGC(
        Expr = ACRG,    
        method = "TCGA",
        idType = "SYMBOL"
)
ACRG_T
ACRG_T <- ACRG_T%>% # force the tool to give a guess for every tumor
        mutate(subtypeTCGA = names(.)[3:6][max.col(.[3:6], ties.method = "first")])
metaA <- pData(dsetA)
metaA$sample <- colnames(exprs(dsetA))
ACRG_with_TCGASubtype <- metaA%>%left_join(ACRG_T, by = "sample")%>%
        mutate(subtypeTCGA = factor(subtypeTCGA, levels = c("MSI", "EBV", "GS", "CIN")))%>%
        select(ID = tumor_id, subtypeACRG = mol_subtype, subtypeTCGA)
            
head(ACRG_with_TCGASubtype)
#-------------Quality Check ACRG-Classifier with ACRG-System---------------
ACRG_A <- classifyGC(
        Expr = ACRG,          
        method = "ACRG", 
        idType = "SYMBOL"
)
rf <- c("MSI", "EMT", "MSS/TP53neg", "MSS/TP53pos")
metaA$sample <- colnames(exprs(dsetA))
checkGC <- metaA%>%left_join(ACRG_A, by = "sample")
checkGC <- checkGC%>%
        mutate(subtype = fct_recode(subtype, "MSS/TP53pos" = "MSS/TP53+"))%>%
        mutate(subtype = fct_recode(subtype, "MSS/TP53neg" = "MSS/TP53-"))%>%
        mutate(subtype = fct_recode(subtype, "EMT" = "MSS/EMT"))%>%
        mutate(subtype = factor(subtype, levels = rf))%>%
        mutate(mol_subtype = factor (mol_subtype, levels = rf))

tab <- table(checkGC$subtype, checkGC$mol_subtype)
mean(checkGC$mol_subtype == checkGC$subtype)
tab
diag(tab)/colSums(tab)
metaA <- pData(dsetA)
metaA$sample <- colnames(exprs(dsetA))

#-------------TCGA-Daten mit ACRG-System klassifizieren --------------------------------
TCGA <- exprs(dsetT)
metaT <- pData(dsetT)
#negative Daten 0 setzen (ca. 16k Daten ~ 2% der Datensätze)
TCGA[TCGA <0] <- 0
TCGA <- TCGA+ min(TCGA)
#-------------Quality Check TCGA Classifier with TCGA-System-----------------
TCGA_T <- classifyGC(
        Expr = TCGA,           # Dein TCGA ExpressionSet
        method = "TCGA",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL"      # Typ der Gen-IDs (meist SYMBOL oder ENSEMBL)
)
TCGA_T <- TCGA_T%>%mutate(subtype = coalesce(subtype, names(.[3:6])[max.col(.[3:6])]))

TCGA_T
rft <- levels(metaT$Gastric_classification)
metaT <- metaT%>%
        mutate (sample = colnames(exprs(dsetT)))%>%
        left_join(TCGA_T, by = "sample")%>%
        rename(subtypeTCGA = subtype)
metaT <- metaT%>%mutate(subtypeTCGA = factor(subtypeTCGA, levels = rft))

tabT <- table(metaT$subtypeTCGA,metaT$Gastric_classification)
tabT
diag(tabT)/colSums(tabT)
sum(diag(tabT))/sum(tabT)
mean(checkGC$mol_subtype == checkGC$subtype)
#-------------TCGA Set with ACRG classifier-----------------------------------
TCGA_A <- classifyGC(
        Expr = TCGA,           # Dein TCGA ExpressionSet
        method = "ACRG",       # Subtyp-System der ACRG (MSI, MSS/EMT, MSS/TP53+, MSS/TP53-)
        idType = "SYMBOL"      # Typ der Gen-IDs (meist SYMBOL oder ENSEMBL)
)
#-------------Data Merging-----------------------------------------------------
TCGA_with_ACRGSubtype <- metaT%>%
        mutate (sample = colnames(exprs(dsetT)))%>%
        left_join(TCGA_A, by = "sample")%>%
        rename(subtypeACRG = subtype)%>%
        mutate(subtypeACRG = fct_recode(subtypeACRG, "MSS/TP53pos" = "MSS/TP53+"))%>%
        mutate(subtypeACRG = fct_recode(subtypeACRG, "MSS/TP53neg" = "MSS/TP53-"))%>%
        mutate(subtypeACRG = fct_recode(subtypeACRG, "EMT" = "MSS/EMT"))%>%
        mutate(subtypeACRG = factor(subtypeACRG, levels = 
                        c("MSI", "MSS/TP53pos", "MSS/TP53neg", "EMT"))) %>%
        left_join(TCGA_T, by = "sample")%>%
        mutate(subtypeTCGA = coalesce(Gastric_classification, subtype))%>%
        mutate(subtypeTCGA = factor(subtypeTCGA, levels = c("MSI", "EBV", "GS", "CIN")))%>%
        select(ID = SAMPLE_ID, subtypeACRG, subtypeTCGA)

head(TCGA_with_ACRGSubtype)

mapped_subtypes <- TCGA_with_ACRGSubtype %>% bind_rows(ACRG_with_TCGASubtype)
sum(is.na(mapped_subtypes))
#-------------Mapped Subtypes in DSETs übertragen---------------------------------
metaA <- metaA%>%
        left_join(mapped_subtypes, by = c("tumor_id" = "ID"))
pData(dsetA) <- metaA
saveRDS(dsetA, "ACRG_EXPR_META.rds")

metaT <- metaT%>%
        left_join(mapped_subtypes, by = c("SAMPLE_ID" = "ID"))
pData(dsetT) <- metaT
saveRDS(dsetT, "TCGA_DSET_CLEAN.rds")

#-------------Survival-Analyse mit beiden Klassifizierungen nach GC-Classifier -------------------------------------------
coxph(Surv(OS_Months, OS_Status) ~ subtypeTCGA ,
              data = compareAT%>%filter(Cohort == "ACRG"))

compareAT <- compareAT%>%left_join(mapped_subtypes, by = c("Sample" = "ID"))
metaA <- metaA %>%left_join(mapped_subtypes, by = c("tumor_id" = "ID"))
metaT <- metaT %>%left_join(mapped_subtypes, by = c("SAMPLE_ID" = "ID"))
ACRG_Surv_T <- cox_uni(compareAT%>%filter(Cohort == "ACRG"), c("subtypeTCGA"))
create_cox_summary_table(ACRG_Surv_T)
render_cox_table(ACRG_Surv_T)
subtyp
ACRG_Surv_T_multi <- cox_multi(compareAT%>%filter(Cohort == "TCGA"), c("subtypeACRG", "subtypeTCGA"), c("Age", "AJCC", "Sex"))
plot_km(compareAT%>%filter(Cohort == "TCGA"), "OS_Months", "OS_Status", "subtypeACRG")
plot_km(compareAT%>%filter(Cohort == "TCGA"), "OS_Months", "OS_Status", "subtypeTCGA")
plot_km(compareAT%>%filter(Cohort == "ACRG"), "OS_Months", "OS_Status", 
        "subtypeACRG")


plot_km(compareAT%>%filter(Cohort == "ACRG"), "OS_Months", "OS_Status", 
        "subtypeACRG", title = "ACRG-Kohorte")
plot_km(compareAT%>%filter(Cohort == "ACRG"), "OS_Months", "OS_Status", 
        "subtypeTCGA", title = "ACRG-Kohorte")

plot_km(compareAT%>%filter(Cohort == "TCGA"), "OS_Months", "OS_Status", 
        "Lauren", title = "ACRG-Kohorte")

plot_km(compareAT%>%filter(Cohort == "TCGA"), "OS_Months", "OS_Status", 
        "subtypeACRG", title = "TCGA-Kohorte")

plot_km(compareAT%>%filter(Cohort == "TCGA"), "OS_Months", "OS_Status", 
        "subtypeTCGA", title = "TCGA-Kohorte")



#----------cox ratio ACRG cohorte
Surv_AT <- cox_adj(compareAT%>%filter(Cohort == "ACRG"), 
                     vars = c("subtypeTCGA", "subtypeACRG"),
                     adjvars = c("Age", "AJCC", "Sex"))
render_cox_table(Surv_AT)
create_cox_summary_table(Surv_AT)
create_cox_summary_table(Surv_TA)

plot_forest4(Surv_AT, sort_by = "hr",
             title = "Adjusted hazard ratio ACRG cohort")

Surv_TAuni<- cox_adj(compareAT%>%filter(Cohort == "ACRG"), 
                     vars = c("subtypeTCGA", "subtypeACRG"))
plot_forest4(Surv_TAuni, sort_by = "hr", 
             title = "univariate hazard ratio ACRG cohort")


#-----cox ratio TCGA cohorte------------------------------ 
Surv_TA <- cox_adj(compareAT%>%filter(Cohort == "TCGA"), 
                         vars = c("subtypeTCGA", "subtypeACRG"),
                         adjvars = c("Age", "AJCC", "Sex"))
render_cox_table(Surv_TA)
plot_forest4(Surv_TA, sort_by = "hr", 
             title = "Adjusted hazard ratio TCGA cohort")

Surv_TAuni<- cox_adj(compareAT%>%filter(Cohort == "TCGA"),
                     vars = c("subtypeTCGA", "subtypeACRG"))
plot_forest4(Surv_TAuni, sort_by = "hr", 
             title = "univariate hazard ratio TCGA cohort")

#--------cox ratio Gesamtdatensatz------------------------
Surv_all <- cox_adj(compareAT, 
                   vars = c("Cohort", "Lauren", "Histology"),
                   adjvars = c("Age", "AJCC", "Sex", "Cohort"))
plot_forest4(Surv_all, sort_by = "hr", 
             title = "cohort adjusted hazard ratio joined")

#-----------------------------ab hier Funktionen-----------
plot_forest3 <- function(df, filter_vars = unique(df$Rubrik), 
                         sort_by = "input", 
                         title = "Forest plot") {
  
  # 1. Daten filtern & Rubriken fixieren
  plot_data <- df %>%
    filter(Rubrik %in% filter_vars) %>%
    mutate(Rubrik = factor(Rubrik, levels = filter_vars))
  
  # 2. Sortierung anwenden
  if (sort_by == "hr") {
    plot_data <- plot_data %>%
      # Innerhalb der Rubrik: Referenz (NA) zuerst, dann nach HR aufsteigend
      arrange(Rubrik, desc(is.na(HR)), HR) 
  } else {
    # Behalte die Reihenfolge aus dem Original-Datensatz bei
    plot_data <- plot_data 
  }
  
  # 3. Eindeutige ID für die Y-Achse erstellen (löst Sortierungsprobleme)
  # row_number() fixiert die soeben erstellte Reihenfolge
  plot_data <- plot_data %>%
    mutate(row_id = row_number(),
           Level_unique = factor(row_id, levels = rev(row_id)))
  
  # 4. Labels erstellen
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
    # Labels werden rechts neben den Fehlerbalken/Punkt gesetzt
    geom_text(aes(label = plot_label, x = ifelse(is.na(conf.high), HR, conf.high)), 
              hjust = -0.1, size = 3, color = "black", na.rm = TRUE) +
    facet_grid(Rubrik ~ ., scales = "free_y", space = "free_y") +
    scale_x_log10(expand = expansion(mult = c(0.1, 0.5))) + 
    # Rückübersetzung der Zeilen-ID in die echten Level-Namen
    scale_y_discrete(labels = setNames(as.character(plot_data$Level), plot_data$row_id)) +
    theme_bw() +
    labs(
      title = title, 
      x = "Hazard Ratio (log scale)", 
      y = ""
    ) +
    theme(
      plot.title = element_text(face = "bold", size = 14, margin = margin(b = 10)),
      strip.text.y = element_text(angle = 0, face = "bold"), 
      panel.grid.minor = element_blank(),
      legend.position = "none"
    ) +
    coord_cartesian(clip = "off")
}

#------------Chart ACRG <-> TCGA Klassifizierung
compareAT <- pData(dsetA) %>%
        mutate(origin = "ACRG")%>%
        dplyr::select(subtypeACRG, subtypeTCGA, origin) %>%
        filter(!is.na(subtypeACRG))%>%
        bind_rows(
                pData(dsetT) %>%
                        mutate(origin = "TCGA")%>%
                        dplyr::select(subtypeACRG, subtypeTCGA, origin)
        )
library(GGally)
head(compareAT)
library(dplyr)
library(ggalluvial)
#%>%filter(Cohort == "TCGA")
ggplot(compareAT, aes(axis1 = subtypeACRG, axis2 = subtypeTCGA)) +
        geom_alluvium(aes(fill = subtypeACRG), width = 1/8) +
        geom_stratum(width = 1/4) +
        geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
        scale_x_discrete(limits = c("ACRG", "TCGA"), expand = c(.05, .05)) +
        labs(title = "ACRG- and TCGA Subtypes") +
        theme_minimal()