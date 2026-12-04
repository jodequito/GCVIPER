regT <- readRDS("data/regulons/TCGA_N499_TF_network.rds")
cotf_regT <- readRDS("data/regulons/COTF_network_TCGA.rds")
length(regT) #1457
"YAP1" %in% names(regT) #FALSE
"YAP1" %in% names(cotf_regT) # TRUE
regT$YAP1 <- cotf_regT$YAP1
length(regT) #1458
"YAP1" %in% names(tf_reg) #TRUE
saveRDS(regT, file = "data/regulons/TF_network_withYAP1.rds")

regTYap <- readRDS("data/regulons/TF_network_withYAP1.rds")



viperTCGA <- viper(dsetT, regTYap)

plot_viper_comparison(v_set = viperTCGA, 
                      gene_name = "YAP1", 
                      hist_col = "subtypeTCGA", 
                      hist_val = "GS")

plot_gene_correlation_color(eset = viperTCGA, 
                            gen_x = "ZEB1", 
                            gen_y = "ZCCHC24",
                            subtyp_wert = "GS", 
                            subtyp_spalte = "subtypeTCGA",
                            #color_by = "p53",
                            #shape_by = "LAUREN",
                            title = "Aktivität")

library(patchwork)

# 1. Definiere deine 6 Wunsch-Proteine
myMRs <- c("ZCCHC24", "GRHL2", "ZEB1", "IRF6", "BNC2","HNF1A")

# 2. Generiere die Plots für alle 6 Proteine in einer Liste
plot_list <- lapply(myMRs, function(gene) {
        plot_viper_comparison(v_set = viperTCGA, 
                              gene_name = gene, 
                              hist_col = "subtypeTCGA", 
                              hist_val = "GS")
})




