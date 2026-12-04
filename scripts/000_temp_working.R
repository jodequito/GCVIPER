run_msviper_subtypes <- function(eset, 
                                 subtype_col, 
                                 tf_network, 
                                 per = 100, 
                                 target_subtype = NULL,
                                 selected_subtypes = NULL,
                                 min_samples = 10) {
        
        # 1. Alle Proben-Subtypen extrahieren
        sample_subtypes <- as.character(pData(eset)[[subtype_col]])
        
        # Häufigkeitstabelle der Subtypen berechnen
        subtype_counts <- table(sample_subtypes)
        
        # Nur Subtypen behalten, die die Mindestgröße (min_samples) erfüllen
        valid_subtypes <- names(subtype_counts[subtype_counts >= min_samples])
        
        # Information an den Nutzer ausgeben, falls Subtypen herausgefiltert wurden
        dropped_subtypes <- setdiff(names(subtype_counts), valid_subtypes)
        if (length(dropped_subtypes) > 0) {
                message("Folgende Subtypen wurden wegen zu geringer Probengröße (< ", min_samples, ") ausgeschlossen:")
                for (ds in dropped_subtypes) {
                        message("  - ", ds, " (n = ", subtype_counts[ds], ")")
                }
        }
        
        # 2. Festlegen, welche Subtypen analysiert werden sollen
        if (!is.null(target_subtype)) {
                # Fall 1: Ein spezifischer Subtyp wurde angefordert
                if (!(target_subtype %in% valid_subtypes)) {
                        stop(paste("Der Subtyp", target_subtype, "erfüllt nicht die Mindestgröße oder existiert nicht."))
                }
                subtypes_to_process <- target_subtype
        } else if (!is.null(selected_subtypes)) {
                # Fall 2: Ein expliziter Vektor wurde übergeben -> Schnittmenge mit validen Gruppen bilden
                subtypes_to_process <- intersect(selected_subtypes, valid_subtypes)
                if (length(subtypes_to_process) == 0) {
                        stop("Keiner der übergebenen 'selected_subtypes' erfüllt die Mindestgröße von ", min_samples)
                }
        } else {
                # Fall 3: Standardverhalten – Alle validen Subtypen verarbeiten
                subtypes_to_process <- valid_subtypes
        }
        
        # 3. msVIPER-Analyse durchführen
        results <- lapply(subtypes_to_process, function(st) {
                message("\nVerarbeite Subtyp: ", st, " (n = ", subtype_counts[st], ")")
                
                # Kontrollgruppe: Alle ANDEREN validen Subtypen (zu kleine Gruppen sind hier ausgeschlossen!)
                others <- setdiff(valid_subtypes, st)
                
                if (length(others) == 0) {
                        stop("Keine ausreichende Kontrollgruppe vorhanden, da alle anderen Subtypen zu klein sind.")
                }
                
                # Signatur berechnen
                sig <- rowTtest(eset, subtype_col, st, others)
                
                # Signatur-Vektor extrahieren
                sig_vector <- (qnorm(sig$p.value / 2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
                
                # Nullmodell berechnen
                nm <- ttestNull(eset, subtype_col, st, others, per = per)
                
                # msVIPER Lauf
                ms <- msviper(sig_vector, tf_network, nm)
                
                return(ms)
        })
        
        # Namen der Liste zuweisen
        names(results) <- subtypes_to_process
        
        return(results)
}


install.packages("future")
install.packages("future.apply")
library(future)
library(future.apply)
# Einmalig installieren
install.packages("future.callr")

# Vor dem Funktionsaufruf laden und aktivieren
library(future)
library(future.callr)

plan(callr)

run_msviper_subtypes_parallel <- function(eset, 
                                          subtype_col, 
                                          tf_network, 
                                          per = 100, 
                                          target_subtype = NULL,
                                          selected_subtypes = NULL,
                                          min_samples = 10) {

        # 1. Aktuellen Zustand sichern
        old_plan <- plan()
        
        # 2. Beim Beenden der Funktion (auch bei Fehlern!) den alten Zustand wiederherstellen
        on.exit(plan(old_plan))
        
        # 3. Callr-Turbo für diese Funktion aktivieren
        library(future)
        library(future.callr)
        plan(callr)
                
        sample_subtypes <- as.character(pData(eset)[[subtype_col]])
        subtype_counts <- table(sample_subtypes)
        valid_subtypes <- names(subtype_counts[subtype_counts >= min_samples])
        
        dropped_subtypes <- setdiff(names(subtype_counts), valid_subtypes)
        if (length(dropped_subtypes) > 0) {
                message("Folgende Subtypen wurden wegen zu geringer Probengröße (< ", min_samples, ") ausgeschlossen:")
                for (ds in dropped_subtypes) {
                        message("  - ", ds, " (n = ", subtype_counts[ds], ")")
                }
        }
        
        if (!is.null(target_subtype)) {
                if (!(target_subtype %in% valid_subtypes)) {
                        stop(paste("Der Subtyp", target_subtype, "erfüllt nicht die Mindestgröße oder existiert nicht."))
                }
                subtypes_to_process <- target_subtype
        } else if (!is.null(selected_subtypes)) {
                subtypes_to_process <- intersect(selected_subtypes, valid_subtypes)
                if (length(subtypes_to_process) == 0) {
                        stop("Keiner der übergebenen 'selected_subtypes' erfüllt die Mindestgröße von ", min_samples)
                }
        } else {
                subtypes_to_process <- valid_subtypes
        }
        
        # HIER RECHNET DER RYZEN NUN PARALLEL: future_lapply statt lapply
        results <- future_lapply(subtypes_to_process, function(st) {
                # Hinweis: Da parallel gerechnet wird, erscheinen Messages im Terminal 
                # eventuell gesammelt am Ende oder leicht versetzt.
                
                others <- setdiff(valid_subtypes, st)
                if (length(others) == 0) return(NULL)
                
                sig <- rowTtest(eset, subtype_col, st, others)
                sig_vector <- (qnorm(sig$p.value / 2, lower.tail = FALSE) * sign(sig$statistic))[, 1]
                
                nm <- ttestNull(eset, subtype_col, st, others, per = per)
                ms <- msviper(sig_vector, tf_network, nm)
                
                return(ms)
        }, future.seed = TRUE) # future.seed = TRUE ist zwingend nötig für korrekte Permutationen/Zufallszahlen!
        
        names(results) <- subtypes_to_process
        # Entfernt eventuelle NULL-Ergebnisse, falls eine Kontrollgruppe leer war
        results <- results[!sapply(results, is.null)]
        
        return(results)
}


# --- Generic Scatterplot Function (Base-R Safe & Ultra-Short) ---





rm(list = ls())









