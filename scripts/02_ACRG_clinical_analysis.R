#-------------------------Datensatz-Exploration Table 1--------------------------
rm(list = ls())
source("00_Generic_functions.R")
# Erste statistische Analyse, Verteilungen Table 1 mit GTSummary-----------------
# dset laden
dsetA <- readRDS("ACRG_EXPR_META.rds")
metaA <- pData(dsetA)
colnames(metaA)
metaA %>%dplyr::select(mol_subtype, lauren, age, gender, ajcc_stage) %>%
        tbl_summary(
                by = mol_subtype,
                statistic = list(all_continuous() ~ "{mean} (±{sd})", all_categorical() ~ "{n} ({p}%)")
        ) %>%
        add_overall(last = FALSE) %>%
        # p-Werte mit Simulation (verhindert den Workspace-Fehler)
        #add_p(test = all_categorical() ~ "chisq.test", 
        #     test.args = all_categorical() ~ list(simulate.p.value = TRUE)) %>%
        bold_labels()%>%
        modify_header(
                all_stat_cols() ~ "**{level}**  \nN = {n} ({style_percent(p)}%)")%>%
        as_flex_table()#%>% optional: save_as_docx(path = "Tabelle1_Magenkarzinom.docx")

#------------ Survival Analyse ACRG Metadaten-----------------------------------
#-------------------------------------------------------------------------------
#Survival Objekt bauen
metaA$surv_obj <- Surv(time  = metaA$OS_mo,event = metaA$OS_STATUS)
# Variablen festlegen und Adjustierungen
vars_test <- c("lauren", "mol_subtype")
vars <- c("mlh1_ihc", "WHO", "lauren", "mol_subtype", "TNM_T", "TNM_N", "TNM_M", 
          "adjuvant_CCRT", "adjuvant_CCRT_cycles", "age", "gender", "ajcc_stage", 
          "primary_location", "gastrectomy")
adjvars <- c("ajcc_stage", "age", "gender")

# A) Univariat (nur die Variablen in 'vars')
ACRG_survTable_uni <- cox_uni(metaA, vars = vars)

# B) Multivariat (jede Variable aus 'vars' adjustiert um AJCC, AGE, SEX)
ACRG_survTable_multi <- cox_multi(metaA, 
                                vars = vars, 
                                adjvars = adjvars)

# Datenexport
export_to_excel(list(
        univar = ACRG_survTable_uni,multivar = ACRG_survTable_multi), file_name = "ACRG_Survival.xlsx")

# summary als Flextable für word: Feature mit HR-Range und p-Level
create_cox_summary_table(ACRG_survTable_uni)
create_cox_summary_table(ACRG_survTable_multi)

sig_features <- ACRG_survTable_uni %>% 
        filter(P_Feature < 0.05) %>% 
        pull(Rubrik) %>% 
        unique()
sig_features
sig_features# gerenderte Detail-Table für Word export
render_cox_table(ACRG_survTable_uni, c(sig_features, "LAUREN"))

# Forest Plots ausgewählter Features
ACRG_survTable_multi
plot_forest(ACRG_survTable_multi, sig_features[1:5])
plot_forest(ACRG_survTable_multi, sig_features[6:8])
plot_forest(ACRG_survTable_multi, sig_features[11:13])
summary(meta$ajcc_stage)
