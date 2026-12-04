rm(list = ls())
# ==============================================================================
# CYTOSCAPE NETWORK PREPARATION: VIPER REGULON & NES COHORT
# ==============================================================================
library(dplyr)
library(purrr)
library(stringr)
library(RCy3)

# --- 1. Daten einlesen & Vorbereiten ---
regT <- readRDS("data/regulons/TCGA_N499_TF_network.rds")
GC_msVipercomplist <- readRDS("results/msViperResults/msViper_Analysis_Subtypes_TCGAst.rds")
msVIPER_TCGA <- readRDS("results/msViperResults/msVIPER_TCGA_TCGA.RDS")

# Expressions-Signatur direkt extrahieren
expression_signature <- tibble(
        id = rownames(msVIPER_TCGA$GS$signature),
        Expression_t = as.numeric(msVIPER_TCGA$GS$signature[, 1])
)

NES_GS_long <- GC_msVipercomplist$msSummary_GS %>%
        select(MR = MR, NES.GS = Stouffer_NES, FDR.GS = FDR_at_cutoff) %>%
        arrange(desc(NES.GS)) %>% 
        mutate(Rang_GS = row_number())

NES_GS_top <- GC_msVipercomplist$top_GS_Surv %>%
        select(MR, 
               NES.GS   = NES_GS,
               FDR.GS   = FDR_Cutoff_GS, 
               NES.Surv = NES_Survival,
               FDR_Surv = FDR_Cutoff_Survival,
               Score    = Score) %>%
        arrange(desc(Score)) %>%
        mutate(Rang_GS = row_number())

# --- 2. Kanten (Interactions) extrahieren & filtern ---
network_edges <- imap_dfr(regT, function(tf_data, tf_name) {
        tibble(
                source = tf_name,
                target = names(tf_data$tfmode),
                Mode   = tf_data$tfmode,       
                Weight = tf_data$likelihood    
        )
})

top_mrs <- NES_GS_long$MR
network_edges_filtered <- network_edges %>%
        filter(source %in% top_mrs) %>%
        as.data.frame()

# --- 3. Node Attribute Table erstellen ---
all_nodes <- unique(c(network_edges_filtered$source, network_edges_filtered$target))

node_attributes <- tibble(id = all_nodes) %>%
        # A) VIPER-Aktivität anfügen
        left_join(
                NES_GS_long %>% select(id = MR, NES_GS = NES.GS, FDR_GS = FDR.GS), 
                by = "id"
        ) %>%
        # B) Reale Genexpression anfügen
        left_join(
                expression_signature, 
                by = "id"
        ) %>%
        mutate(
                NodeType = if_else(id %in% NES_GS_long$MR & !is.na(NES_GS), "Master_Regulator", "Target_Gene"),
                
                # Logische Bereinigung für reine Target-Gene vs. Master Regulatoren
                NES_GS       = if_else(NodeType == "Master_Regulator", NES_GS, 0),
                FDR_GS       = if_else(NodeType == "Master_Regulator", FDR_GS, 1), 
                Expression_t = coalesce(Expression_t, 0)
        ) %>%
        as.data.frame()

#check
alle_gene <- unique(c(network_edges_filtered$source, network_edges_filtered$target))
missing_nodes <- setdiff(alle_gene, node_attributes$id)
missing_nodes


# --- 4. Direct Push to Cytoscape ---
cytoscapePing()
createNetworkFromDataFrames(
        nodes      = node_attributes,       
        edges      = network_edges_filtered, 
        title      = "Viper_Regulon_Network", 
        collection = "TCGA_Cohort"
)



#------------------Top_MRs analysis----------------------------------------

#-------------Top 10 Upregulators-----------------------------------------------
top_10_mrs <- NES_GS_top %>%
        filter(NES.GS > 0) %>%
        slice_max(order_by = Score, n = 2)%>%
        pull(MR)
top_10_mrs
top_10_mrs <- NES_GS_top%>%filter(NES.GS<0)%>%head(5)
# Schritt 2: Kanten der Ebene 1 filtern (MRs -> direkte Targets)

edges_level1 <- network_edges_filtered %>%
        filter(source %in% top_10_mrs)


# Optional aber genial für den Fokus: Behalte nur Targets, die von MINDESTENS 2 MRs geteilt werden
shared_targets <- edges_level1 %>%
        group_by(target) %>%
        filter(n() >= 1) %>%
        pull(target) %>%
        unique()

edges_level1_focused <- edges_level1 %>%
        filter(target %in% shared_targets)

# Schritt 3: Kanten der Ebene 2 filtern (Die "Downstreams": Wenn die Targets selbst wieder andere regulieren)
# Wir schauen, ob die gefundenen Targets im Gesamtnetzwerk selbst als Quelle für weitere Gene dienen
edges_level2 <- network_edges %>%
        filter(source %in% shared_targets)

# Beide Ebenen kombinieren
final_edges <- bind_rows(edges_level1_focused, edges_level2)%>%
        filter(source %in% node_attributes$id & target %in% node_attributes$id)

# Passende Node-Attribute extrahieren
alle_gene <- unique(c(final_edges$source, final_edges$target))




final_nodes <- node_attributes %>%
        filter(id %in% alle_gene)

# JETZT IN CYTOSCAPE REINSCHIESSEN (Cytoscape muss im Hintergrund offen sein)
cytoscapePing()
createNetworkFromDataFrames(
        nodes = final_nodes,
        edges = final_edges,
        title = "Top-up 2 MRs ZCCHC24 ZFPM2 all Targets and Downstreams"
        #collection = "VIPER_Workflow"
)

View(final_edges)
colnames(final_edges)
colnames(final_nodes)
nrow(final_edges)
alle_gene <- unique(c(network_edges_filtered$source, network_edges_filtered$target))
missing_nodes <- setdiff(alle_gene, node_attributes$id)
missing_nodes
#--------------Generische Übertragung--------------------------------------
library(dplyr)
library(RCy3)

send_network_to_cytoscape <- function(genes, 
                                      network_edges, 
                                      node_attributes, 
                                      level = 2, 
                                      min_shared_mrs = 1, 
                                      title = "Network Analysis", 
                                      collection = "VIPER_Workflow") {
        
        message("Prüfe Cytoscape-Verbindung...")
        cytoscapePing()
        
        # --- SCHRITT 1: Ebene 1 filtern (Eingabegene -> direkte Targets) ---
        edges_l1 <- network_edges %>% 
                filter(source %in% genes)
        
        # --- SCHRITT 2: Shared Targets Option anwenden ---
        if (min_shared_mrs > 1) {
                message(paste0("Filter auf Targets, die von mindestens ", min_shared_mrs, " MRs geteilt werden..."))
                shared_targets <- edges_l1 %>% 
                        group_by(target) %>% 
                        filter(n() >= min_shared_mrs) %>% 
                        pull(target) %>% 
                        unique()
                
                edges_l1 <- edges_l1 %>% filter(target %in% shared_targets)
        }
        
        # --- SCHRITT 3: Ebene 2 filtern (Downstreams der Targets) ---
        final_edges <- edges_l1
        if (level >= 2) {
                message("Extrahiere Downstream-Ziele (Ebene 2)...")
                targets_l1 <- unique(edges_l1$target)
                edges_l2 <- network_edges %>% filter(source %in% targets_l1)
                final_edges <- bind_rows(edges_l1, edges_l2)
        }
        
        # --- SCHRITT 4: Konsistenz-Abgleich für Node-Attribute ---
        # Alle einzigartigen Gene aus den finalen Kanten extrahieren
        alle_netzwerk_gene <- unique(c(final_edges$source, final_edges$target))
        
        # Vorhandene Attribute filtern
        final_nodes <- node_attributes %>% 
                filter(id %in% alle_netzwerk_gene)
        
        # Fehlende Nodes identifizieren (Wichtig für fehlerfreien Cytoscape-Import!)
        missing_nodes <- setdiff(alle_netzwerk_gene, final_nodes$id)
        
        if (length(missing_nodes) > 0) {
                warning(paste(length(missing_nodes), "Gene fehlen in den Node-Attributen. Sie werden automatisch ergänzt."))
                
                # Erstelle leere Dummy-Spalten basierend auf der Struktur deiner node_attributes
                dummy_nodes <- data.frame(id = missing_nodes, stringsAsFactors = FALSE)
                for (col in colnames(node_attributes)) {
                        if (col != "id") {
                                dummy_nodes[[col]] <- NA
                        }
                }
                # Fehlende Nodes an die finalen Nodes anhängen
                final_nodes <- bind_rows(final_nodes, dummy_nodes)
        }
        
        # --- SCHRITT 5: Cytoscape Export ---
        message(paste0("Sende Netzwerk '", title, "' an Cytoscape..."))
        createNetworkFromDataFrames(
                nodes = final_nodes, 
                edges = final_edges, 
                title = title, 
                collection = collection
        )
        
        message("Erfolgreich abgeschlossen!")
        return(list(edges = final_edges, nodes = final_nodes))
}
library(dplyr)
#----------Anwendung Generische Export---------------------------------------
meine_gene <- NES_GS_top %>%
        filter(NES.GS > 0)%>%
        slice_max(order_by = Score, n = 10)%>%pull(MR)# %>% 
bind_rows(
        NES_GS_top %>%
                filter(NES.GS > 0) %>%
                slice_max(order_by = Score, n = 5)
) %>%
        pull(MR)
meine_gene <- c("ZCCHC24")
meine_gene
# Szenario 1: Ebene 2 (alle Targets + Downstreams) + Nur Targets von >= 2 MRs
res2 <- send_network_to_cytoscape(
        genes = meine_gene,
        network_edges = network_edges_filtered, # Dein Gesamt- oder gefiltertes Kantennetzwerk
        node_attributes = node_attributes,
        level = 1,
        min_shared_mrs = 3,                      # Filtert auf geteilte Targets
        title = "Top 10 UP MRs Level 1 (Shared 3+)",
        collection = "VIPER_Workflow"
)

res3 <- send_reverse_network_to_cytoscape(
        targets = meine_gene,
        network_edges = network_edges_filtered, # Dein Gesamt- oder gefiltertes Kantennetzwerk
        node_attributes = node_attributes,
        level = 1,
        min_shared_targets = 2,                      # Filtert auf geteilte Targets
        title = "Top 5 Down + ups MRs as targets Level 2, Shared",
        collection = "VIPER_Workflow"
)
View(res3$edges)


res4 <- send_network_to_cytoscape(
        genes = c("E2F2"),
        network_edges = network_edges_filtered, # Dein Gesamt- oder gefiltertes Kantennetzwerk
        node_attributes = node_attributes,
        level = 2,
        min_shared_mrs = 1,                      # Filtert auf geteilte Targets
        title = "E2F2 Level 2",
        collection = "Single_Genes"
)
res5 <- send_reverse_network_to_cytoscape(
        targets = c("MYBL2"),
        network_edges = network_edges_filtered,
        node_attributes = node_attributes,
        level = 2,
        min_shared_targets = 1,
        title = "MYBL2 as target, level 2",
        collection = "Single_Genes"
)


Top_10_level1_shared3 <- getSelectedNodes()


sichtbare_gene <- getSelectedNodes()
check_GS <- NES_GS_long%>%filter(MR %in% sichtbare_gene)
check_GS
writexl::write_xlsx(check_GS, "GS_up_down_regulators.xlsx")
ZCCHC_24_direct_partners <- NES_GS_long%>%filter(MR %in% sichtbare_gene) 
ZCCHC_24_direct_partners
writexl::write_xlsx(ZCCHC_24_direct_partners, "ZCCHC24_direct_partners.xlsx")

#-------------Generic function send to cytoscape--------------------------------
send_network_to_cytoscape <- function(genes, 
                                      network_edges, 
                                      node_attributes, 
                                      level = 2, 
                                      min_shared_mrs = 1, 
                                      title = "Network Analysis", 
                                      collection = "VIPER_Workflow") {
        
        message("Prüfe Cytoscape-Verbindung...")
        cytoscapePing()
        
        if (level == 0) {
                message("Filtere auf Ebene 0: Nur Verbindungen zwischen den Eingabegenen...")
                final_edges <- network_edges %>% 
                        filter(source %in% genes & target %in% genes)
        } else {
                
                # --- SCHRITT 1: Ebene 1 filtern (Eingabegene -> direkte Targets) ---
                edges_l1 <- network_edges %>% 
                        filter(source %in% genes)
                
                # --- SCHRITT 2: Shared Targets Option anwenden ---
                if (min_shared_mrs > 1) {
                        message(paste0("Filter auf Targets, die von mindestens ", min_shared_mrs, " MRs geteilt werden..."))
                        shared_targets <- edges_l1 %>% 
                                group_by(target) %>% 
                                filter(n() >= min_shared_mrs) %>% 
                                pull(target) %>% 
                                unique()
                        
                        edges_l1 <- edges_l1 %>% filter(target %in% shared_targets)
                }
                
                # --- SCHRITT 3: Ebene 2 filtern (Downstreams der Targets) ---
                final_edges <- edges_l1
                if (level >= 2) {
                        message("Extrahiere Downstream-Ziele (Ebene 2)...")
                        targets_l1 <- unique(edges_l1$target)
                        edges_l2 <- network_edges %>% filter(source %in% targets_l1)
                        final_edges <- bind_rows(edges_l1, edges_l2)
                }
        }
        
        # --- SCHRITT 4: Konsistenz-Abgleich für Node-Attribute ---
        # Alle einzigartigen Gene aus den finalen Kanten extrahieren
        alle_netzwerk_gene <- unique(c(final_edges$source, final_edges$target))
        
        # Vorhandene Attribute filtern
        final_nodes <- node_attributes %>% 
                filter(id %in% alle_netzwerk_gene)
        
        # Fehlende Nodes identifizieren (Wichtig für fehlerfreien Cytoscape-Import!)
        missing_nodes <- setdiff(alle_netzwerk_gene, final_nodes$id)
        
        if (length(missing_nodes) > 0) {
                warning(paste(length(missing_nodes), "Gene fehlen in den Node-Attributen. Sie werden automatisch ergänzt."))
                
                # Erstelle leere Dummy-Spalten basierend auf der Struktur deiner node_attributes
                dummy_nodes <- data.frame(id = missing_nodes, stringsAsFactors = FALSE)
                for (col in colnames(node_attributes)) {
                        if (col != "id") {
                                dummy_nodes[[col]] <- NA
                        }
                }
                # Fehlende Nodes an die finalen Nodes anhängen
                final_nodes <- bind_rows(final_nodes, dummy_nodes)
        }
        
        # --- SCHRITT 5: Cytoscape Export ---
        message(paste0("Sende Netzwerk '", title, "' an Cytoscape..."))
        createNetworkFromDataFrames(
                nodes = final_nodes, 
                edges = final_edges, 
                title = title, 
                collection = collection
        )
        
        message("Erfolgreich abgeschlossen!")
        return(list(edges = final_edges, nodes = final_nodes))
}

#------------------Send reverse network (meine_gene als targets-----------------
send_reverse_network_to_cytoscape <- function(targets, 
                                              network_edges, 
                                              node_attributes, 
                                              level = 1, 
                                              min_shared_targets = 1, 
                                              title = "Reverse Network Analysis", 
                                              collection = "VIPER_Workflow") {
        
        library(dplyr)
        library(RCy3)
        
        message("Prüfe Cytoscape-Verbindung...")
        cytoscapePing()
        
        # =========================================================================
        # KANTEN-FILTERUNG (REVERSE LOGIK)
        # =========================================================================
        if (level == 0) {
                message("Filtere auf Ebene 0: Nur Verbindungen zwischen den Eingabe-Targets...")
                final_edges <- network_edges %>% 
                        filter(source %in% targets & target %in% targets)
        } else {
                
                # --- SCHRITT 1: Ebene 1 filtern (Direkte Sources -> Eingabe-Targets) ---
                message("Filtere auf Ebene 1: Direkt vorgeschaltete Sources (Regulatoren)...")
                edges_l1 <- network_edges %>% 
                        filter(target %in% targets)
                
                # --- SCHRITT 2: Shared Option anwenden ---
                if (min_shared_targets > 1) {
                        message(paste0("Filter auf Sources, die mindestens ", min_shared_targets, " der Targets regulieren..."))
                        shared_sources <- edges_l1 %>% 
                                group_by(source) %>% 
                                filter(n() >= min_shared_targets) %>% 
                                pull(source) %>% 
                                unique()
                        
                        edges_l1 <- edges_l1 %>% filter(source %in% shared_sources)
                }
                
                # --- SCHRITT 3: Ebene 2 filtern (Upstream-Regulatoren der Sources) ---
                final_edges <- edges_l1
                if (level >= 2) {
                        message("Extrahiere Upstream-Regulatoren (Ebene 2)...")
                        sources_l1 <- unique(edges_l1$source)
                        edges_l2 <- network_edges %>% filter(target %in% sources_l1)
                        final_edges <- bind_rows(edges_l1, edges_l2)
                }
        }
        
        if (nrow(final_edges) == 0) {
                stop("Abbruch: Keine passenden Interaktionen im Netzwerk gefunden.")
        }
        
        # =========================================================================
        # NODE-KONSISTENZPRÜFUNG
        # =========================================================================
        message("Bereite Node-Attribute vor...")
        # Alle eindeutigen IDs aus den gefilterten Kanten extrahieren
        alle_netzwerk_gene <- unique(c(final_edges$source, final_edges$target))
        
        # Bestehende Attribute filtern
        final_nodes <- node_attributes %>% 
                filter(id %in% alle_netzwerk_gene)
        
        # Fehlende Nodes identifizieren (Wichtig für fehlerfreien Cytoscape-Import!)
        missing_nodes <- setdiff(alle_netzwerk_gene, final_nodes$id)
        
        if (length(missing_nodes) > 0) {
                warning(paste(length(missing_nodes), "IDs fehlen in den Node-Attributen. Sie werden automatisch als Dummy ergänzt."))
                
                # Erstelle leere Dummy-Spalten basierend auf der Struktur von node_attributes
                dummy_nodes <- data.frame(id = missing_nodes, stringsAsFactors = FALSE)
                for (col in colnames(node_attributes)) {
                        if (col != "id") {
                                dummy_nodes[[col]] <- NA
                        }
                }
                # Fehlende Nodes an die finalen Nodes anhängen
                final_nodes <- bind_rows(final_nodes, dummy_nodes)
        }
        
        # =========================================================================
        # CYTOSCAPE EXPORT
        # =========================================================================
        message(paste0("Sende Netzwerk '", title, "' an Cytoscape..."))
        createNetworkFromDataFrames(
                nodes = final_nodes, 
                edges = final_edges, 
                title = title, 
                collection = collection
        )
        
        message("Erfolgreich abgeschlossen!")
        return(list(edges = final_edges, nodes = final_nodes))
}


