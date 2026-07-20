#-------------Klinische Analyse-------------------------------------------------
source("00_Generic_functions.R")

#-------------------------Datensatz-Exploration Table 1--------------------------
# Erste statistische Analyse, Verteilungen Table 1 mit GTSummary-----------------
# dset laden
dset <- readRDS("TCGA_DSET_CLEAN.rds")
meta <- pData(dset)
write_xlsx(meta, "TCGA_meta.xlsx")
meta %>%#filter(LAUREN != "EAC")%>%
        # NAs in der Gruppierung als eigene Spalte definieren
        mutate(Gastric_classification = Gastric_classification %>% 
                       fct_na_value_to_level("not classified")) %>%
        select(Gastric_classification, LAUREN, Histo, AGE, SEX, AJCC) %>%
        tbl_summary(
                by = Gastric_classification,
                statistic = list(all_continuous() ~ "{mean} (±{sd})", all_categorical() ~ "{n} ({p}%)")
        ) %>%
        add_overall(last = FALSE) %>%
        # p-Werte mit Simulation (verhindert den Workspace-Fehler)
        #add_p(test = all_categorical() ~ "chisq.test", 
              #test.args = all_categorical() ~ list(simulate.p.value = TRUE)) %>%
        bold_labels()%>%
        modify_header(
                all_stat_cols() ~ "**{level}**  \nN = {n} ({style_percent(p)}%)")%>%
        as_flex_table()#%>% optional: save_as_docx(path = "Tabelle1_Magenkarzinom.docx")

#------------ Survival Analyse TCGA Metadaten-----------------------------------
#-------------------------------------------------------------------------------

#Survival Objekt bauen
surv_obj <- Surv(time  = meta$OS_MONTHS,event = meta$OS_STATUS)
# Variablen festlegen und Adjustierungen
vars_test <- c("Histo", "Gastric_classification")
vars <- setdiff(names(meta), 
        c("OS_MONTHS", "OS_STATUS", "SAMPLE_ID", "PATIENT_ID", "DFS_MONTHS", "DFS_STATUS", 
        "PFS_STATUS", "PFS_MONTHS", "DSS_MONTHS", "DSS_STATUS", "AJCC_PATHOLOGIC_TUMOR_STAGE"))
adjvars <- c("AJCC", "AGE", "SEX")

# A) Univariat (nur die Variablen in 'vars')
TCGA_survTable_uni <- run_cox(meta, vars = vars) 

# B) Multivariat (jede Variable aus 'vars' adjustiert um AJCC, AGE, SEX)
TCGA_survTable_multi <- run_cox(meta, 
                       vars = vars, 
                       adj_vars = c("AJCC", "AGE", "SEX"))

# Datenexport
export_to_excel(list(
        TCGA_survTable_uni,TCGA_survTable_multi))

# summary als Flextable für word: Feature mit HR-Range und p-Level
create_cox_summary_table(TCGA_survTable_uni)
create_cox_summary_table(TCGA_survTable_multi)

sig_features <- TCGA_survTable_multi %>% 
        filter(P_Feature < 0.05) %>% 
        pull(Rubrik) %>% 
        unique()

# gerenderte Detail-Table für Word export
render_cox_table(TCGA_survTable_multi, c(sig_features, "LAUREN"))

# Forest Plots ausgewählter Features
varsForest <- sig_features[1:4]
myforest <- plot_forest(TCGA_survTable_uni, varsForest)
myforest
