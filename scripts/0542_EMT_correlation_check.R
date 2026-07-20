library(Biobase)
library(pheatmap)

#--------------------------------------------------
# Signaturen
#--------------------------------------------------

EMT_core <- c("VIM","FN1","ZEB1","ZEB2","SNAI1","SNAI2","TWIST1",
              "CDH2","ITGB1","TGFBI","COL1A1","COL3A1","MMP2","MMP9","SPARC")

Epithelial_core <- c("CDH1","EPCAM","KRT8","KRT18","KRT19","OCLN","CLDN3","CLDN4")

CAF_core <- c("FAP","ACTA2","PDGFRB","THY1","TAGLN","COL1A1","COL1A2",
              "COL3A1","POSTN","DCN","LUM","BGN","VCAN")

TGFB_core <- c("TGFBI","SERPINE1","PMEPA1","SMAD7","SKIL","ID1","ID3",
               "INHBA","CTGF","THBS1","COL1A1","COL3A1")

ECM_core <- c("COL1A1","COL1A2","COL3A1","COL5A1","COL5A2","FN1",
              "POSTN","SPARC","BGN","VCAN","LUM","TNC","MMP2","MMP9","TIMP1")

signatures <- list(
        EMT = EMT_core,
        Epithelial = Epithelial_core,
        CAF = CAF_core,
        TGFB = TGFB_core,
        ECM = ECM_core
)

#--------------------------------------------------
# Expressionsmatrix
#--------------------------------------------------

expr <- exprs(dsetYonsei2)

#--------------------------------------------------
# Signatur-Scores (Mittelwert der Z-Expression)
#--------------------------------------------------

signature_scores <- sapply(signatures, function(genes){
        
        genes_present <- intersect(genes, rownames(expr))
        
        colMeans(
                expr[genes_present, , drop = FALSE],
                na.rm = TRUE
        )
        
})

signature_scores <- as.data.frame(signature_scores)

#--------------------------------------------------
# VIPER-Matrix
#--------------------------------------------------

viper_mat <- exprs(Yonsei2_Viper)

#--------------------------------------------------
# Regulatoren
#--------------------------------------------------

regulators <- final_meta$MR[1:20]

regulators <- intersect(regulators, rownames(viper_mat))

#--------------------------------------------------
# Spearman-Korrelationen
#--------------------------------------------------

cor_matrix <- matrix(
        NA,
        nrow = length(regulators),
        ncol = ncol(signature_scores),
        dimnames = list(regulators,
                        colnames(signature_scores))
)

p_matrix <- cor_matrix

for(reg in regulators){
        
        vip <- as.numeric(viper_mat[reg, ])
        
        for(sig in colnames(signature_scores)){
                
                score <- signature_scores[, sig]
                
                ct <- cor.test(
                        vip,
                        score,
                        method = "spearman"
                )
                
                cor_matrix[reg, sig] <- unname(ct$estimate)
                p_matrix[reg, sig] <- ct$p.value
                
        }
}

#--------------------------------------------------
# Ausgabe
#--------------------------------------------------

round(cor_matrix, 3)

signif(p_matrix, 3)

#--------------------------------------------------
# Heatmap
#--------------------------------------------------
library(corrplot)
corrplot(
        cor_matrix,
        method = "color",
        type = "full",
        addCoef.col = "black",
        number.cex = 0.8,
        tl.col = "black",
        tl.srt = 45,
        mar = c(0,0,1,0),
        title = "VIPER activity vs Hallmark signatures"
)
