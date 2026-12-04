dsetCCLE <- readRDS("data/cells/CCLE_52lines_STAD_EAC.rds")
View(pData(dsetCCLE))

viperCCLE <- viper(dsetCCLE, regT, method = "scale")
library(ggplot2)
library(Biobase)
library(dplyr)
CCLE_viper$tan_ntp_call
library(ggplot2)
library(Biobase)
library(dplyr)

plot_viper_gene_boxplot <- function(eset, gene_name, category_name, valid_categories = NULL) {
        # 1. Validierung
        if (!gene_name %in% rownames(exprs(eset))) stop(paste("Gene", gene_name, "not found!"))
        
        # 2. Daten extrahieren und filtern
        df_plot <- pData(eset) %>%
                mutate(Gene_Value = as.numeric(exprs(eset)[gene_name, ]))
        
        if (!is.null(valid_categories)) {
                df_plot <- df_plot %>% filter(.data[[category_name]] %in% valid_categories)
        }
        
        # 3. Minimalistischer Plot
        ggplot(df_plot, aes(x = .data[[category_name]], y = Gene_Value, fill = .data[[category_name]])) +
                geom_boxplot(outlier.shape = NA) +
                geom_jitter(width = 0.2, alpha = 0.15, size = 0.8) +
                #stat_summary(fun = mean, geom = "point", shape = 18, size = 2.5, color = "darkred") +
                #stat_summary(fun = mean, geom = "text", aes(label = sprintf("μ=%.2f", after_stat(y))), 
                #             vjust = -1.0, size = 2.5, fontface = "bold", color = "black") +
                theme_minimal() +
                theme(legend.position = "none", panel.grid.major.x = element_blank()) +
                labs(title = paste(gene_name, "Activity"), x = NULL, y = "NES Score")
}

myMRsProl <- c("E2F1", "E2F2", "FOXM1", "TCF19", "MYBL2", "SALL4")

plot_viper_gene_boxplot(viperTCGA, "SALL4", "subtypeCGS")

library(patchwork)

# 1. Definiere deine 6 Wunsch-Proteine
myMRs <- c("ZCCHC24", "GRHL2", "ZEB1", "IRF6", "BNC2","HNF1A", "E2F2")
myMRsH <- c("PGR", "AR")

# 2. Generiere die Plots für alle 6 Proteine in einer Liste
plot_list <- lapply(myMRsProl, function(gene) {
        plot_viper_gene_boxplot(eset = viperCCLE, 
                                gene_name = gene, 
                                category_name =  "tan_ntp_call")
})
plot_list <- lapply(myMRsProl, function(gene) {
        plot_viper_comparison(viperTCGA, gene, hist_col="subtypeTCGA", hist_val = "GS")
})        
# 3. Ordne die Plots als 3x2-Raster im Plotfenster an
# wrap_plots kombiniert die Liste, ncol=2 erzwingt das 3x2 Layout
wrap_plots(plot_list, ncol = 2)




library(ggplot2)
library(Biobase)
library(dplyr)
library(ggpubr) # Für statistische Vergleiche im Plot

plot_viper_significance <- function(eset, gene_name, category_name, valid_categories = NULL, ref_group = NULL) {
        # 1. Validierung und Datenextraktion
        if (!gene_name %in% rownames(exprs(eset))) stop(paste("Gene", gene_name, "not found!"))
        
        df_plot <- pData(eset) %>%
                mutate(Gene_Value = as.numeric(exprs(eset)[gene_name, ]))
        
        if (!is.null(valid_categories)) {
                df_plot <- df_plot %>% filter(.data[[category_name]] %in% valid_categories)
        }
        
        # 2. Basis-Plot erstellen
        p <- ggplot(df_plot, aes(x = .data[[category_name]], y = Gene_Value, fill = .data[[category_name]])) +
                geom_boxplot(outlier.shape = NA) +
                geom_jitter(width = 0.2, alpha = 0.15, size = 0.8) +
                stat_summary(fun = mean, geom = "point", shape = 18, size = 2.5, color = "darkred") +
                theme_minimal() +
                theme(legend.position = "none", panel.grid.major.x = element_blank()) +
                labs(title = paste(gene_name, "Activity"), x = NULL, y = "NES Score")
        
        # 3. p-Werte dynamisch hinzufügen
        if (length(unique(df_plot[[category_name]])) == 2) {
                # Wenn genau 2 Gruppen vorliegen: Wilcoxon-Test (gerichtet oder ungerichtet)
                p <- p + stat_compare_means(
                        method = "wilcox.test", 
                        label = "p.format", 
                        label.x.npc = "center", 
                        vjust = -0.5
                )
        } else if (!is.null(ref_group)) {
                # Wenn > 2 Gruppen und eine Referenzgruppe definiert ist: Vergleiche alle gegen 'ref_group'
                p <- p + stat_compare_means(
                        method = "wilcox.test", 
                        ref.group = ref_group, 
                        label = "p.signif", # Zeigt Signifikanz-Sterne (*, **, ***)
                        vjust = 0.5
                )
        } else {
                # Wenn > 2 Gruppen ohne Referenzgruppe: Globaler Kruskal-Wallis-Test oben im Plot
                p <- p + stat_compare_means(label.y = max(df_plot$Gene_Value) * 1.1)
        }
        
        return(p)
}
plot_viper_significance(viperCCLE, "BNC2", "tan_ntp_call", c("G-INT", "G-DIF"))



#-----------Klassizifierung mit super 6-----------------------------
# 1. Expressionsmatrix extrahieren, Name als Spalte hinzufügen und als Data Frame konvertieren
exCCLE <- cbind(Name = rownames(exprs(dsetCCLE)), as.data.frame(exprs(dsetCCLE)))

# 2. Auf die 120 Gene filtern (dplyr)
exCCLE <- exCCLE %>% filter(Name %in% genes120)

# 3. Als tabulatorgetrennte Textdatei exportieren
write.table(exCCLE, 
            file = "data/consensus/CCLE.txt",
            sep = "\t", 
            row.names = FALSE, 
            quote = FALSE)
# 4. read in data from https://kasaha1.shinyapps.io/gpics120/
CGS_CCLE <- read.table("data/consensus/CGS_CCLE_52lines_STAD_EAC.txt", header = TRUE)
idx_T <- match(rownames(pData(dsetCCLE)), CGS_CCLE$Sample)
dsetCCLE$subtypeCGS <- CGS_CCLE$Class[idx_T]
viperCCLE <- viper(dsetCCLE, regT, method = "scale")
saveRDS(dsetCCLE, "data/cells/dsetCCLC_CGS_classified.rds")
viperCCLE <- viper(dsetCCLE, regT, method = "scale")
plot_viper_gene_boxplot(dsetCCLE, "ZEB1", "subtypeCGS")

plot_list <- lapply(myMRs, function(gene) {
        plot_viper_gene_boxplot(eset = viperCCLE, 
                                gene_name = gene, 
                                category_name =  "subtypeCGS")
})

# 3. Ordne die Plots als 3x2-Raster im Plotfenster an
# wrap_plots kombiniert die Liste, ncol=2 erzwingt das 3x2 Layout
wrap_plots(plot_list, ncol = 2)











#------------------------------------------------
