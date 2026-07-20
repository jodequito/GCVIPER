#-------------Klinische Analyse-------------------------------------------------
source("00_Generic_functions.R")
#------------- ACRG klinische Daten mit Genexpression verbinden-----------------
rm(list = ls())
dset <- readRDS("ACRG_GSE62254_fRMA_Dset.rds")
ACRG_meta <- read_excel("ACRG_Metadata_edited.xlsx")
ACRG_meta <- ACRG_meta %>%
        mutate (tumor_id = paste0("T", tumor_id))%>%
        mutate(OS_STATUS = case_when(
                follow_up_status %in% c("dead_dueto_relapse", "dead_no_disease", "dead_unknown") ~ 1,
                follow_up_status %in% c("alive_no_disease", "alive_relapse") ~ 0,
                TRUE ~ NA_real_  # Falls es fehlende Werte gibt
        ))
pData(dset)

#--------------in Faktoren umwandeln--------------------------------------------
#0. Faktoren reinigen
ajcc_valid <- c("I", "II", "III", "IV")
ACRG_meta$ajcc_stage[!ACRG_meta$ajcc_stage %in% ajcc_valid] <- NA
lauren_valid <- c("intestinal", "diffuse", "mixed")
ACRG_meta$lauren [!ACRG_meta$lauren %in% lauren_valid] <- "NOS"
WHO_valid <- c("md", "pd", "wd", "mucinous", "papillary", "signet", "undifferentiated", "other")
ACRG_meta$WHO[!ACRG_meta$WHO %in% WHO_valid] <- "Other"
table(ACRG_meta$WHO)

# 1. Definition der Spalten-Gruppen
ids <- c("tumor_id", "scri_no", "sample_name")
ordinale_felder <- c("TNM_stage", "TNM_T", "TNM_N", "TNM_M", "ajcc_stage")
numerische_felder <- c("age", "nodes_sampled", "n_pos_nodes", "DFS_mo", "OS_mo")
# 2. Transformation

ACRG_meta <- ACRG_meta %>%
        mutate(
                # Alle Textspalten in Faktoren umwandeln & nach Häufigkeit sortieren
                # (IDs, Ordinale und Numerische Felder werden ausgeschlossen)
                across(where(is.character) & !any_of(c(ids, ordinale_felder)), 
                       ~ fct_infreq(as.factor(.x))),
                
                # Ordinale Felder als sortierte Faktoren (Standard-Sortierung meist ausreichend)
                across(any_of(ordinale_felder), ~ factor(.x, ordered = FALSE)),
                
                # Sicherstellen, dass numerische Felder auch Zahlen sind
                across(any_of(numerische_felder), as.numeric),
                
                across(where(is.factor), ~ fct_lump_min(.x, min = 3, other_level = NA))
        )%>%
        mutate(mol_subtype = fct_recode(mol_subtype, "MSS/TP53pos" = "MSS/TP53+"))%>%
        mutate(mol_subtype = fct_recode(mol_subtype, "MSS/TP53neg" = "MSS/TP53-"))



#-------------------Meta ACRG dem Metaframe des RDS Expressionsets zuordnen-----
pData(dset)<- pData(dset)%>%left_join(ACRG_meta, by = "tumor_id")
rm(ACRG_meta)
saveRDS(dset, "ACRG_EXPR_META.rds")
rownames(pData(dsetA))
colnames(exprs(dsetA))
rownames(pData(dsetT))
colnames(exprs(dsetT))
#---------------ACRG: integrate new healthy/normal samples into the dset--
######----------
dsetAcontrol <- readRDS("ACRG_full_fRMA_Dset.rds") # ACRG_Genexpressionsdaten +  normale Proben
metaAcontrol <- pData(dsetAcontrol)
dsetA<-readRDS("ACRG_EXPR_META.rds")
metaA <- pData(dsetA)     
library(forcats)
metaACfull <-metaAcontrol%>%
        left_join(metaA, by = "tumor_id")%>%
        mutate(sample_type = ifelse(str_starts(tumor_id, "T"), "Tumor", "Normal"))
        #mutate(subtypeTCGA = fct_expand(subtypeTCGA, "normal"), # "normal" als mögliches Level anmelden
        #        subtypeTCGA = if_else(!str_starts(tumor_id, "T"), "normal", as.character(subtypeTCGA)),
        #       subtypeTCGA = as.factor(subtypeTCGA)) # Zurück in Faktor umwandeln
unique(metaACfull$subtypeTCGA)
table(metaACfull$sample_type, metaACfull$subtypeTCGA, useNA = "ifany")

pData(dsetAcontrol) <- metaACfull
saveRDS(dsetAcontrol, "ACRG_EXPR_META_plusnormals.rds")








# Die Recurrences bereinigen
# Bereich festlegen (z. B. Spalte 5 bis 11)
idx <- 5:11
df$Recurrence <- ifelse(rowSums(df[, idx] == 1, na.rm = TRUE) > 0, 
                        colnames(df[, idx])[max.col(df[, idx] == 1, ties.method = "first")], 
                        "0")


