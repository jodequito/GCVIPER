# this script develops synergy analysis based on TCGA regulon. 

mra <- msCGS_TCGA$CGS1
mra <- msviperCombinatorial(mra, myMRsProl)
plot(mra, cex=.7)
mra <- msviperSynergy(mra)
plot(mra)
summary(mra, 30)
View(mra$es)
synnergy <- get_msviper_dataframe(mra)
View(synnergy)
a <- mra$es$synergy
synnergy$syn <- a
View(synnergy)


install.packages("msigdbr")
library(viper)
library(msigdbr)

library(viper)

# 1. Tan-Datei einlesen (passt Spaltennamen flexibel an, Spalte 1 = Gen, letzte/Phänotyp-Spalte = Epi/Mes)
tan_df <- read.delim("data/signatures/Tan_2014_Epi_Mes.txt", stringsAsFactors = FALSE)
# Falls Set-Spalte ("Tumor"/"CellLine") existiert, auf "Tumor" filtern:
if ("Set" %in% colnames(tan_df)) tan_df <- subset(tan_df, Set == "Tumor")

# 2. aREA Gesamt-Effektstärke (NES) von ZEB1 auf die Tan-Sets berechnen
sig_vec <- if (is.matrix(msCGS_TCGA$CGS1$signature)) msCGS_TCGA$CGS1$signature[, 1] else msCGS_TCGA$signature
alle_gene <- names(sig_vec)

# Spalten für Epi & Mes aus der Datei erkennen (sucht nach "Epi" und "Mes" in allen Textspalten)
epi_genes <- unique(tan_df[apply(tan_df, 1, function(r) any(grepl("Epi", r, ignore.case = TRUE))), 1])
mes_genes <- unique(tan_df[apply(tan_df, 1, function(r) any(grepl("Mes", r, ignore.case = TRUE))), 1])

sig_mat <- cbind(
        Tan_Epi = as.numeric(alle_gene %in% epi_genes),
        Tan_Mes = as.numeric(alle_gene %in% mes_genes)
)
rownames(sig_mat) <- alle_gene

area_res <- aREA(eset = sig_mat, regulon = regTYap["ZEB1"])
print(round(area_res$nes, 2)) # Effektstärke (NES) auf Gesamtebene

# 3. Einzelgen-Tabelle: Alle ZEB1-Zielgene, die in deiner Tan-Datei vorkommen
zeb1_targets <- names(regTYap[["ZEB1"]]$tfmode)
treffer      <- intersect(zeb1_targets, tan_df[, 1])
idx          <- match(treffer, zeb1_targets)

df_einzelgene <- data.frame(
        Gen        = treffer,
        Tan_Status = ifelse(treffer %in% epi_genes, "Epithelial", "Mesenchymal"),
        tfmode     = round(unname(regTYap[["ZEB1"]]$tfmode[idx]), 3),
        likelihood = round(unname(regTYap[["ZEB1"]]$likelihood[idx]), 3),
        TCGA_Z     = round(unname(sig_vec[treffer]), 2)
)

df_einzelgene <- df_einzelgene[order(df_einzelgene$tfmode), ]
print(df_einzelgene)

# Nach Effektstärke (tfmode) sortieren und ausgeben
df_einzelgene <- df_einzelgene[order(df_einzelgene$tfmode), ]
print(df_einzelgene)

library(viper)

# 1. Tan-Datei und TCGA-Signatur einmalig vorbereiten
tan_df <- read.delim("Tan_2014_Epi_Mes.txt", stringsAsFactors = FALSE)
if ("Set" %in% colnames(tan_df)) tan_df <- subset(tan_df, Set == "Tumor")

epi_genes <- unique(tan_df[apply(tan_df, 1, function(r) any(grepl("Epi", r, ignore.case = TRUE))), 1])
mes_genes <- unique(tan_df[apply(tan_df, 1, function(r) any(grepl("Mes", r, ignore.case = TRUE))), 1])

sig_vec <- if (is.matrix(msCGS_TCGA$signature)) msCGS_TCGA$signature[, 1] else msCGS_TCGA$signature
alle_gene <- names(sig_vec)

sig_mat <- cbind(
        Tan_Epi = as.numeric(alle_gene %in% epi_genes),
        Tan_Mes = as.numeric(alle_gene %in% mes_genes)
)
rownames(sig_mat) <- alle_gene

# 2. Generische Analyse-Funktion für beliebige Regulator-Vektoren
# 2. Generische Analyse-Funktion für beliebige Regulator-Vektoren
teste_synergie_emt <- function(tf_vektor, regulon_obj = regTYap, msviper_obj = msCGS_TCGA$CGS1) {
        
        # Prüfen, ob alle TFs im Regulon vorhanden sind
        fehlende <- setdiff(tf_vektor, names(regulon_obj))
        if (length(fehlende) > 0) stop("Nicht im Regulon gefunden: ", paste(fehlende, collapse = ", "))
        
        # Gemeinsame Zielgene (Schnittmenge) aller übergebenen TFs ermitteln
        target_listen <- lapply(tf_vektor, function(tf) names(regulon_obj[[tf]]$tfmode))
        gemeinsame_targets <- Reduce(intersect, target_listen)
        
        cat("\n========================================\n")
        cat("Getestetes Set:", paste(tf_vektor, collapse = " + "), "\n")
        cat("Gemeinsame Zielgene gesamt:", length(gemeinsame_targets), "\n")
        
        if (length(gemeinsame_targets) < 5) {
                warning("Weniger als 5 gemeinsame Zielgene gefunden – Schnittmenge zu klein für aREA!")
                return(NULL)
        }
        
        # Numerisch sicheres Auslesen von tfmode & likelihood für jedes TF im Vektor
        tfmode_mat <- sapply(tf_vektor, function(tf) {
                idx <- match(gemeinsame_targets, names(regulon_obj[[tf]]$tfmode))
                unname(regulon_obj[[tf]]$tfmode[idx])
        })
        
        like_mat <- sapply(tf_vektor, function(tf) {
                idx <- match(gemeinsame_targets, names(regulon_obj[[tf]]$tfmode))
                unname(regulon_obj[[tf]]$likelihood[idx])
        })
        
        # Richtungskorrigierte Matrix für das Co-Regulon (verhindert 0.00 bei Antagonisten)
        adj_tfmode_mat <- sapply(tf_vektor, function(tf) {
                richtung <- sign(msviper_obj$es$nes[tf])
                if (is.na(richtung) || richtung == 0) richtung <- 1
                tfmode_mat[, tf] * richtung
        })
        
        # Co-Regulon für die Schnittmenge bauen
        cluster_name <- paste(tf_vektor, collapse = "--")
        co_reg <- list(list(
                tfmode     = setNames(rowMeans(adj_tfmode_mat), gemeinsame_targets),
                likelihood = setNames(rowMeans(like_mat), gemeinsame_targets)
        ))
        names(co_reg) <- cluster_name
        
        # aREA Vergleich: Einzelne TFs vs. gemeinsame Schnittmenge
        test_regs <- c(regulon_obj[tf_vektor], co_reg)
        area_res  <- aREA(eset = sig_mat, regulon = test_regs)
        
        cat("\n--- aREA NES Vergleich (Tan_Epi vs. Tan_Mes) ---\n")
        print(round(area_res$nes, 2))
        
        # Einzelgen-Tabelle für alle gemeinsamen Ziele, die auf der Tan-Liste stehen
        tan_treffer <- intersect(gemeinsame_targets, tan_df[, 1])
        
        if (length(tan_treffer) == 0) {
                cat("\nKeine gemeinsamen Zielgene direkt auf der Tan-Liste.\n")
                df_genes <- NULL
        } else {
                pos <- match(tan_treffer, gemeinsame_targets)
                
                # Separate tfmode-Spalten pro Regulator erstellen
                tf_spalten <- as.data.frame(round(tfmode_mat[pos, , drop = FALSE], 3))
                colnames(tf_spalten) <- paste0("tfmode_", tf_vektor)
                
                df_genes <- cbind(
                        data.frame(
                                Gen        = tan_treffer,
                                Tan_Status = ifelse(tan_treffer %in% epi_genes, "Epithelial", "Mesenchymal")
                        ),
                        tf_spalten,
                        data.frame(
                                Mean_likelihood = round(rowMeans(like_mat[pos, , drop = FALSE]), 3),
                                TCGA_Z          = round(unname(sig_vec[tan_treffer]), 2)
                        )
                )
                df_genes <- df_genes[order(df_genes$TCGA_Z), ]
                
                cat("\n--- Gemeinsame Tan-Treffer-Gene (", nrow(df_genes), ") ---\n", sep = "")
                print(df_genes, row.names = FALSE)
        }
        
        # Gibt beide Ergebnisse als Liste zurück (für spätere Weiterverarbeitung)
        invisible(list(area_nes = area_res$nes, tan_genes = df_genes, all_shared = gemeinsame_targets))
}


# --- ANWENDUNG: Beliebige Paare oder Vektoren testen ---
res_paar1 <- teste_synergie_emt(c("ZCCHC24", "GRHL2"))

# Weitere Beispiele zum direkten Austauschen:
# res_paar2 <- teste_synergie_emt(c("ZEB1", "SNAI2"))
# res_trio  <- teste_synergie_emt(c("ZEB1", "TWIST1", "SNAI1"))



msBasis <- msTCGA_TCGA$GS
msComb <- msviperCombinatorial(msBasis, c(myMRs, "YAP1"))
msSyn <- msviperSynergy(msComb)
# 1. Signifikante Synergie-Paare aus msSyn holen (p < 0.05)
sig_paare <- names(which(msSyn$es$p.value < 0.05))
sig_vec   <- if (is.matrix(msSyn$signature)) msSyn$signature[, 1] else msSyn$signature
tan_alle  <- union(epi_genes, mes_genes)

# 2. Long-Format mit separaten tfmodes für beide Regulatoren
tabelle <- do.call(rbind, lapply(sig_paare, function(paar) {
        targets <- intersect(names(msSyn$regulon[[paar]]$tfmode), tan_alle)
        if (length(targets) == 0) return(NULL)
        
        # Paarnamen sauber in einen Textvektor zerlegen und Element 1 & 2 greifen
        tfs <- unlist(strsplit(paar, "--", fixed = TRUE))
        tf1 <- tfs[1]
        tf2 <- tfs[2]
        
        # Sicherheitsabfrage, falls ein Regulon-Eintrag leer ist
        if (is.null(msBasis$regulon[[tf1]]) || is.null(msBasis$regulon[[tf2]])) return(NULL)
        
        data.frame(
                Paar          = paar,
                Syn_NES  = round(msSyn$es$nes[paar], 2),
                Syn_pval = signif(msSyn$es$p.value[paar], 3),
                Gen           = targets,
                Gen_Typ       = ifelse(targets %in% epi_genes, "Epithelial", "Mesenchymal"),
                mode_TF1    = round(unname(msBasis$regulon[[tf1]]$tfmode[targets]), 3),
                mode_TF2    = round(unname(msBasis$regulon[[tf2]]$tfmode[targets]), 3),
                Signatur_Z    = round(unname(sig_vec[targets]), 2),
                row.names     = NULL
        )
}))

print(tabelle)


# --- BEISPIELE ZUM DIREKTEN SELEKTIEREN ---
# subset(tabelle, Gen == "CDH1")
print(subset(tabelle, grepl("YAP", Paar)))
summary(msSyn)
