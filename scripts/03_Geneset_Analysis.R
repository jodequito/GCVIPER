#-------------This script performs Limma differential analysis including
# Camera Hallmark enrichment analysis. generic methods in 00_generic_functions.R
source("00_Generic_functions.R")
#----------------Gene_Sets for Hallmark enrichment, gene_atlas = Gene Names------
library(msigdbr)
library(org.Hs.eg.db)
m_df <- msigdbr(species = "Homo sapiens", collection = "H")
gene_sets <- split(x = m_df$gene_symbol, f = m_df$gs_name) # for camera algorithm
gene_atlas <- AnnotationDbi::select(org.Hs.eg.db, keys = keys(org.Hs.eg.db, "SYMBOL"), 
                                    columns = "GENENAME", keytype = "SYMBOL")

rm(m_df)
library(tidyverse)
gene_mapping <- enframe(gene_sets, name = "Hallmark", value = "SYMBOL") %>%
        unnest(SYMBOL) %>%  # Macht aus der Liste pro Zeile einzelne Zeilen
        group_by(SYMBOL) %>%
        summarise(Hallmark_Pathways = paste(Hallmark, collapse = ", "), .groups = "drop")%>%
        mutate(Hallmark_Pathways = stringr::str_remove_all(Hallmark_Pathways, "HALLMARK_"))
detach("package:msigdbr", unload = TRUE)
detach("package:org.Hs.eg.db", unload = TRUE)
detach("package:AnnotationDbi", unload = TRUE)
write_rds(gene_atlas, "Data/gene_atlas.rds")
write_rds(gene_mapping, "Data/gene_mapping.rds")
write_rds(gene_sets, "Data/gene_sets.rds")

#-----------------Differential analysis and Hallmark enrichment-----------------
# 1. Analysis for TCGA subtypes-------------------------------------------------
# Load dataset
dsetT <- readRDS("TCGA_DSET_CLEAN.rds")
TCGA_diffLim_Subtyp <- run_DiffLimmaCam(dsetT, "Gastric_classification", gene_sets = gene_sets)


## Plot the result of the Hallmark analysis
plot_camera_comparison(TCGA_diffLim_Subtyp$camera)
## Export the result
export_to_excel(TCGA_diffLim_Subtyp$tables, suffix = "Genes", file_name = "TCGA_Diff_LIMM.xlsx")
export_to_excel(TCGA_diffLim_Subtyp$camera, suffix = "Camera", file_name = "TCGA_Diff_LIMM.xlsx")
# 2. Analysis for LAUREN Histology

plot_camera_comparison(TCGA_diffLim_Subtyp$camera, 
                       plot_title = "Hallmark enrichment analysis TCGA subtypes")


##-------Diff analysis & Hallmark enrichtment ACRG-------------------------------
##-------------------------------------------------------------------------------
dsetA <- readRDS("ACRG_EXPR_META.rds")
metaA <- pData(dsetA)
exprs_s <- exprs(dsetA)
# Limma differential analysis for molecular subtype
ACRG_difflim_Subtyp <- run_DiffLimmaCam(dsetA, "mol_subtype",
                                        confounders = c("ajcc_stage", "age", "gender"),
                                        gene_sets = gene_sets)
ACRG_difflim_Lauren <- run_DiffLimmaCam(dsetA, "lauren",
                                        confounders = c("ajcc_stage", "age", "gender"),
                                        gene_sets = gene_sets)

#-----------Cox Regression für Gene---------------------------------------------
# uses run_gene_cox for gene differential analysis for survival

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
View(cox_ACRG)
# extrahiere Z-Scores
cox_Z_ACRG <- cox_ACRG$Z
names(cox_Z_ACRG) <- rownames(cox_ACRG)
#------------Cox Analyse TCGA------------------------------------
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

# cameraPR for hallmark enrichment analysis based on gene Ranking (Z-statistic)
hallmark_Surv <- cameraPR(cox_Z_ACRG, gene_sets)
# Cox-Regression Daten an Ergebnisliste anfügen und plotten
hallmark_Surv <- hallmark_Surv%>%as.data.frame()%>%mutate(Pathway = rownames(.))
ACRG_difflim_Subtyp$camera <- append(ACRG_difflim_Subtyp$camera, list(surv = hallmark_Surv))
ACRG_difflim_Subtyp$tables <- append(ACRG_difflim_Subtyp$tables, list(surv = cox_df))
plot_camera_comparison(list(Survival = hallmark_Surv))
plot_camera_comparison(ACRG_difflim_Subtyp$camera)

#------------data enrichmet for results with gene names and hallmarks----------------------
ACRG_difflim_Subtyp$tables <- enrich_limma_tables(ACRG_difflim_Subtyp$tables, 
                                                  gene_atlas = gene_atlas,
                                                  pathway_mapping = pathway_mapping)

ACRG_difflim_Lauren$tables <- enrich_limma_tables(ACRG_difflim_Lauren$tables, 
                                                  gene_atlas = gene_atlas,
                                                  pathway_mapping = pathway_mapping)

# plotting the camera analysis results------------------------------------------
plot_camera_comparison(ACRG_difflim_Subtyp$camera, 
                       plot_title = "Hallmark enrichment analysis ACRG subtypes")

plot_camera_comparison(c(ACRG_difflim_Lauren$camera[1],ACRG_difflim_Subtyp$camera), 
                       plot_title = "Hallmark enrichment analysis ACRG Lauren & Subtype")

# export data-------------------------------------------------------------------
export_to_excel(ACRG_difflim_Subtyp$tables, suffix = "Genes", file_name = "ACRG_Diff_LIMM.xlsx")
export_to_excel(ACRG_difflim_Subtyp$camera, suffix = "Camera", file_name = "ACRG_Diff_LIMM.xlsx")



#-----------------------------------Comparison TCGA - ACRG----------------------
# we just plot the gene-profile hallmark analysis of the subtypes
# in the corresponding cohort
plot_camera_comparison(c(TCGA_diffLim_Subtyp$camera[3], ACRG_difflim_Subtyp$camera[1])
                      , plot_title = "Hallmark enrichment comparison ACRG EMT vs. TCGA GS")




