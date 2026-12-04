#### STAD-EAC-Analysis: Dieses Skript liest BioportalDaten und die Nature 2017 Publikations-Excel ein
#### Input 1: Bioportal-Daten: RSEM-STAD-EAC-16752x499.txt = TCGA Genexpressionsdaten von 499 STAD und EAC
#### Input 2: Bioportal-Daten: STAD_N440xxx.txt, ESCA_N182xxx.txt = TCGA Klinikdaten
#### Input 3: Nature 2017-Daten: Clinical_TCGA_ESCC_EAC_STAD.xlsx
#### Output: saveRDS(list(TCGA_expr_mat = expr_mat, TCGA_meta_df = meta_df), file = "TCGA_EXPR_META_RDS.rds")

#1) Lese Bioportal Genexpr-Daten ein EAC und STAD
df_genexp <- read.table("RSEM-STAD-EAC-16752x499.txt", sep = "\t",
                        header = TRUE, 
                        stringsAsFactors = FALSE)
Proben <- colnames (df_genexp)
Gene <- df_genexp$gene
GenSamples <- data.frame("SAMPLE_ID" = chartr(".", "-", Proben[-1])) # 499 Samples relevant

#2) klinische Bioportal Daten einlesen
clinSampSTAD440 <- read.table("STAD_N440_cBioPortal_data_clinical_sample.txt",
                              sep = "\t", header = TRUE,stringsAsFactors = FALSE)
clinPatSTAD440 <- read.table("STAD_N440_cBioPortal_data_clinical_patient.txt",
                             sep = "\t", header = TRUE,stringsAsFactors = FALSE)                               
clinSampEAC182 <- read.table("ESCA_N182_cBioPortal_data_clinical_sample.txt",
                             sep = "\t", header = TRUE,stringsAsFactors = FALSE, quote = "")
clinPatEAC182 <- read.table("ESCA_N182_cBioPortal_data_clinical_patient.txt",
                            sep = "\t", header = TRUE,stringsAsFactors = FALSE)                               
#Patienten und Sample-Daten der STAD und EAC zusammenführen
allPatSTADEAC <- rbind(clinPatSTAD440, clinPatEAC182)
allSampSTADEAC<- rbind(clinSampSTAD440, clinSampEAC182)

library(readxl)
#3) klinische Nature 2017 Supplement Daten
clinTCGA_ESCC_EAC_STAD <- read_excel("data/TCGA/Clinical_TCGA_ESCC_EAC_STAD.xlsx")

# 4) relevante Daten definieren
clinFields <- read.table("data/TCGA/mt_TCGA_RelMetafields.txt", header = TRUE)

#5) Erzeugen der klinischen Gesamtliste

clinMetaTCGA <- GenSamples %>%
        left_join(allSampSTADEAC, by = "SAMPLE_ID")%>% #Proben STAD und EAC
        left_join(allPatSTADEAC, by = "PATIENT_ID")%>% #Patientendaten STAD und EAC
        left_join(clinTCGA_ESCC_EAC_STAD, by = c("PATIENT_ID" = "barcode"))%>%
        select(clinFields$FIELD) #Feldauswahl
rownames(clinMetaTCGA) <- clinMetaTCGA$SAMPLE_ID

# 6) Schreiben der Gesamtiste Klinik als Excel
write_xlsx(clinMetaTCGA, "clinMetaTCGA.xlsx") # excel erzeugen
# 7) Expression-Set mit klinischen Metadaten speichern als RDS
expr_mat <- as.matrix(df_genexp)
rownames(expr_mat)<- expr_mat[,1]
expr_mat <- expr_mat[,-1] ## Expressionsmatrix generieren
storage.mode(expr_mat) <- "numeric"
meta_df <- data.frame(readxl::read_excel("clinMetaTCGA.xlsx"))# Metadaten einlesen
rownames(meta_df)<- chartr("-", ".",meta_df$SAMPLE_ID) 
meta_df <- type.convert(meta_df, as.is = TRUE)
all(colnames(expr_mat) %in% rownames(meta_df)) # check, ob expression und Meta konsistent (Spalten und Zeilen)
library(Biobase)
eset <- ExpressionSet(assayData = expr_mat, phenoData = AnnotatedDataFrame(meta_df))
saveRDS(eset, file = "TCGA_DSET_RAW.rds")
rm(list = ls()) # Speicher leeren

#-------------------------------------------------------------------------------
# Data Engineering / Vorbereitung für weitere Analysen: Mappings, Variablen, Finetuning
#-------------------------------------------------------------------------------
#Input: RDS_Objekt "TCGA_DSET_RAW.rds" Erzeugt mit TCGA_Data_import_to_RDS_N499.R
#options(scipen = 0)
#### Daten einlesen und extrahieren
dset <- readRDS("TCGA_DSET_RAW.rds")
meta <- as_tibble(pData(dset))
rownames(meta) <- meta$SAMPLE_ID

# ----------------Block Datenaufbereitung des Metaframes für Survival-Analyse,----------------------------------------------- 
#----------------dazu Mapping Location und Lauren Histologie----------------------------------------------------------------
mapLocation<-read.table("MapICD10Location.txt", sep = "\t", header = TRUE, stringsAsFactors = TRUE)
meta <- meta %>%
        left_join(mapLocation, by = c("ICD_O_3_SITE" = "ICD_10")) %>%
        # 1. Erst Typen bereinigen (Zahlen erkennen)
        mutate(OS_MONTHS = as.numeric(gsub(",", ".", OS_MONTHS))) %>%
        type.convert(as.is = TRUE) %>%
        
        # 2. Status und AJCC berechnen
        mutate(
                OS_STATUS = ifelse(OS_STATUS == "1:DECEASED", 1, 0),
                AJCC = sub("([ABC])$", "", AJCC_PATHOLOGIC_TUMOR_STAGE),
                
                # Histo-Mapping (Ersetzt dein Histo <- factor...)
                Histo = factor(ICD_O_3_HISTOLOGY,
                               levels = c("8140/3", "8144/3", "8145/3", "8211/3", "8255/3", "8260/3", "8480/3", "8490/3"),
                               labels = c("nos", "intestinal", "diffuse", "tubular", "nos", "papillary", "mucinous", "signet ring"))
        ) %>%
        
        # 3. LAUREN Klassifikation
        mutate(LAUREN = case_when(
                grepl("ESCA", SUBTYPE) ~ "EAC",
                Histo %in% c("diffuse", "signet ring") | grepl("diffuse", CANCER_TYPE_DETAILED, ignore.case = TRUE) ~ "GAC Diffuse",
                Histo %in% c("intestinal", "tubular", "papillary") | grepl("intestinal", CANCER_TYPE_DETAILED, ignore.case = TRUE) ~ "GAC Intestinal",
                Histo %in% c("mixed", "mucinous") ~ "GAC NOS", # Tippfehler 'moucinous' korrigiert
                TRUE ~ "GAC NOS"
        )) %>%
        select(-c(DIAGNOSIS_ICD10, ICD_O_3_HISTOLOGY, ICD_O_3_SITE))%>%  
        # 4. Faktoren umwandeln & Baseline setzen
        # (IDs sollten hier vorher ausgeschlossen sein oder via any_of)
        mutate(across(where(is.character) & 
                              !any_of(c("GRADE", "AJCC", "AJCC_PATHOLOGIC_TUMOR_STAGE", "PATH_M_STAGE", "PATH_T_STAGE", "PATH_N_STAGE", "PATIENT_ID", "SAMPLE_ID")), 
                      ~ fct_infreq(as.factor(.x))))
pData(dset)<- meta
rownames(pData(dsetT)) <- gsub("\\-", ".", pData(dsetT)$SAMPLE_ID)
saveRDS(dsetT, file = "data/TCGA/TCGA_DSET_CLEAN.rds")
rm(list = ls()) # Speicher leeren
#------------------------------Check Level mit wenigen Beobachtungen--------------------------
small_levels <- meta %>%
        # 1. Spalten wählen
        select(where(is.factor)) %>% 
        select(-any_of(c("PATIENT_ID", "SAMPLE_ID"))) %>%
        # 2. Ins Langformat bringen (alle Spalten untereinander)
        pivot_longer(everything(), names_to = "Feature", values_to = "Level") %>%
        # 3. Zählen pro Feature und Level
        count(Feature, Level) %>%
        # 4. Filter: Nur die problematischen N < 5
        filter(n < 5) %>%
        # 5. Sortieren (kleinste zuerst)
        arrange(n)

# Ergebnis anzeigen
print(small_levels)








