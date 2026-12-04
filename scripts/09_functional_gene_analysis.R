# 09 additional analysis
library(Biobase)
library(dplyr)
dsetT <- readRDS("data/TCGA/TCGA_DSET_CLEAN.rds")
pData(dsetT) <- pData(dsetT) %>% mutate(subtype_Hist_GEN = rbind(subtypeTCGA, LAUREN))
library(viper)
table(dsetT$subtype_Hist_GEN)


library(viper)
msViper_CIN_GS_diffuse_vs_rest <- run_msviper_subtypes_parallel(
        dsetT, "subtype_Hist_GEN",
        tf_network = regT,
        per = 100, 
        target_subtype = c("CIN GAC Diffuse", "GS GAC Diffuse", "CIN GAC Intestinal")
)
msViper_CIN_GS_diffuse_vs_rest$`GS GAC Diffuse`$es$nes["KDM1A"]

dsetT$
        msViper_CIN_GS_diffuse_vs_rest <- run_msviper_subtypes_parallel(
                dsetT, "subtype_Hist_GEN",
                tf_network = regT,
                per = 100, 
                target_subtype = c("CIN GAC Diffuse", "GS GAC Diffuse", "CIN GAC Intestinal")
        )
meta <- pData(dsetT)
clinTCGA_ESCC_EAC_STAD <- read_excel("data/TCGA/Clinical_TCGA_ESCC_EAC_STAD.xlsx")

clinTCGA_ESCC_EAC_STAD$TP53_mutation
head(clinTCGA_ESCC_EAC_STAD$barcode)
head(meta$PATIENT_ID)
meta <- meta %>% 
        left_join(
                clinTCGA_ESCC_EAC_STAD %>% select(barcode, p53 = TP53_mutation), 
                by = c("PATIENT_ID" = "barcode")
        )
rownames(meta) <- meta$SAMPLE_ID
pData(dsetT) <- meta
rownames(pData(dsetT))
colnames(exprs(dsetT))
msVIPER_TP53 <- run_msviper_subtypes_parallel(
        dsetT, "p53",
        tf_network = regT,
        per = 100, 
        target_subtype = c("1")
)
library(viper)
viper_TCGA<- viper(dsetT, regT)

viper_TCGA$p

plot_gene_correlation_color(eset = viper_TCGA, 
                            gen_x = "ZEB1", 
                            gen_y = "GRHL2",
                            subtyp_wert = "GS", 
                            subtyp_spalte = "subtypeTCGA",
                            #color_by = "p53",
                            #shape_by = "LAUREN",
                            title = "Aktivität")
library(Biobase)
library(ggplot2)

plot_gene_correlation <- function(eset, gen_x, gen_y, subtyp_wert = NULL, subtyp_spalte = Null, title = NULL) {
        # 1. Daten extrahieren
        df <- data.frame(X = exprs(eset)[gen_x, ], Y = exprs(eset)[gen_y, ], Sub = pData(eset)[[subtyp_spalte]])
        
        # 2. Optionaler Subtyp-Filter
        if (!is.null(subtyp_wert)) {
                df <- subset(df, Sub == subtyp_wert)
        }
        
        # 3. Statistik berechnen
        ct <- cor.test(df$X, df$Y)
        lbl <- paste0("R = ", round(ct$estimate, 2), "\np = ", format.pval(ct$p.value, digits = 2))
        
        # 4. Titel generieren: Immer "GenX vs GenY" + optionales Suffix
        main_title <- paste(gen_x, "vs", gen_y)
        if (!is.null(title)) {
                main_title <- paste(main_title, "-", title)
        }
        
        # 5. Plot erzeugen
        ggplot(df, aes(X, Y)) +
                geom_point(alpha = 0.6) +
                geom_smooth(method = "lm", se = TRUE, color = "red") +
                annotate("text", x = -Inf, y = Inf, label = lbl, hjust = -0.2, vjust = 1.2, size = 4) +
                labs(title = main_title, x = gen_x, y = gen_y) +
                theme_minimal()
}

plot_gene_correlation_color <- function(eset, gen_x, gen_y, 
                                        subtyp_wert = NULL, subtyp_spalte = NULL, 
                                        color_by = NULL, shape_by = NULL, title = NULL) {
        
        # 1. Basis-Daten extrahieren (Gen-Aktivitäten)
        df <- data.frame(
                X = exprs(eset)[gen_x, ], 
                Y = exprs(eset)[gen_y, ]
        )
        
        # 2. Phänotyp-Annotationsspalten hinzufügen
        if (!is.null(subtyp_spalte)) { df$Sub <- pData(eset)[[subtyp_spalte]] }
        if (!is.null(color_by))      { df$ColorGroup <- as.factor(pData(eset)[[color_by]]) }
        if (!is.null(shape_by))      { df$ShapeGroup <- as.factor(pData(eset)[[shape_by]]) }
        
        # 3. Optionaler Subtyp-Filter
        if (!is.null(subtyp_wert) && !is.null(subtyp_spalte)) {
                df <- subset(df, Sub == subtyp_wert)
        }
        
        # 4. Statistik berechnen
        ct <- cor.test(df$X, df$Y)
        lbl <- paste0("R = ", round(ct$estimate, 2), "\np = ", format.pval(ct$p.value, digits = 2))
        
        # 5. Titel generieren
        main_title <- paste(gen_x, "vs", gen_y)
        if (!is.null(title)) {
                main_title <- paste(main_title, "-", title)
        }
        
        # 6. Plot schrittweise aufbauen
        p <- ggplot(df, aes(x = X, y = Y))
        
        # Punkte je nach vorhandenen Parametern flexibel mappen
        if (!is.null(color_by) && !is.null(shape_by)) {
                p <- p + geom_point(aes(color = ColorGroup, shape = ShapeGroup), alpha = 0.7, size = 2)
        } else if (!is.null(color_by)) {
                p <- p + geom_point(aes(color = ColorGroup), alpha = 0.7, size = 2)
        } else if (!is.null(shape_by)) {
                p <- p + geom_point(aes(shape = ShapeGroup), alpha = 0.7, size = 2)
        } else {
                p <- p + geom_point(alpha = 0.7, size = 2)
        }
        
        # 7. Trendlinie (global) und Design-Elemente hinzufügen
        p <- p + 
                geom_smooth(method = "lm", se = TRUE, color = "red") + 
                annotate("text", x = -Inf, y = Inf, label = lbl, hjust = -0.2, vjust = 1.2, size = 4, fontface = "bold") +
                labs(title = main_title, x = gen_x, y = gen_y, color = color_by, shape = shape_by) +
                theme_minimal()
        
        return(p)
}
