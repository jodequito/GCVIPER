# VIPER-GC – Paper-Pipeline

Alle Skripte werden aus dem **Projekt-Root** ausgeführt (RStudio-Projekt `GC_Analysis.Rproj` öffnen).
Jedes Skript lädt zuerst `paper/00_Setup.R` (Pakete, Pfade, Seed).

## Ablauf

| Nr. | Skript | Input | Output |
|---|---|---|---|
| 00 | `00_Setup.R` | – | `PATHS`, `FILES`, Seed |
| 01 | `01_Data_Engineering.R` | `data/` (Rohdaten, siehe unten) | `exprData/*.rds`, `ARACNe/*.rds`, `output/01_*` |
| 02 | `02_Functions_Paper.R` | – | Funktionen für 03–05 |
| 03 | `03_msViper_Paper.R` | `exprData/`, `ARACNe/` | `VIPER/cox_msviper.rds`, große Objekte in `PATHS$msviper_big` |
| 04 | `04_Figures_Tables_Paper.R` | `exprData/`, `VIPER/`, `msviper_big` | `output/paperPlots.rds`, Tabelle 1 |
| 05 | `05_Fig7_BRCA.R` | `data/other_cohorts/BRCA`, `results/msViperResults` | `paperPlots$fig7_BRCA` |
| – | `manuscript/*.qmd` | `output/paperPlots.rds` | Manuskript (HTML/PDF/DOCX) |

Große msVIPER-Objekte (mehrere GB) liegen außerhalb von OneDrive, standardmäßig `C:/msVIPER_Big`.
Auf einem anderen Rechner per Umgebungsvariable setzen: `Sys.setenv(MSVIPER_BIG = "D:/...")`.

## Paper-Datensätze (Output von 01)

| Datei | Kohorte | Proben | Gene |
|---|---|---|---|
| `dsetTCGA_subtypes_N499.rds` | TCGA STAD + EAC (für die Analysen: EAC ausgeschlossen, N=420) | 499 | 16 752 |
| `dsetACRG_subtypes_N300.rds` | ACRG GSE62254 | 300 | 22 185 |
| `dsetYonsei_subtypes_N357_GSE84433.rds` | Yonsei GSE84433 (Subserie von GSE84437) | 357 | 25 125 |
| `dsetSing_subtypes_N192_GSE15459.rds` | Singapore GSE15459 | 192 | 23 521 |

Einheitliche `pData`-Spalten: `Sex, AJCC, Age, OS_months, OS_Status, Lauren, subtypeACRG, subtypeTCGA, subtypeCGS`.

### Subtyp-Regeln

* **subtypeTCGA**:
  * TCGA: publizierte Klassifikation (`Gastric_classification`, Nature 2017); wo diese fehlt, der GCclassifier.
  * Alle anderen Kohorten: GCclassifier. Unsichere Calls bekommen die Klasse mit maximaler Wahrscheinlichkeit.
* **subtypeACRG**:
  * ACRG: publizierter `mol_subtype` (Cristescu 2015).
  * Alle anderen Kohorten: GCclassifier.
* **subtypeCGS**: Consensus-Klassifikation nach Jeong et al. (Mol Cancer 2023) über deren Web-App (E5).
* **Vorverarbeitung vor dem GCclassifier**: Negative Expressionswerte werden für TCGA und Singapore auf 0 gesetzt.
* **Yonsei**:
  * Wird mit allen 433 Proben der beiden Subserien klassifiziert und erst danach auf GSE84433 eingeschränkt.
  * AJCC wird aus pT/pN abgeleitet (ohne M), Lauren ist nicht verfügbar.

## Externe Vorstufen (nicht in R reproduziert)

| ID | Schritt | Ergebnisdatei in `data/` |
|---|---|---|
| E1 | TCGA: RSEM-Matrix und Klinik von cBioPortal (STAD N=440, ESCA N=182), Supplement der Nature-2017-Publikation | `TCGA/RSEM-STAD-EAC-16752x499.txt`, `TCGA/*_cBioPortal_*.txt`, `TCGA/Clinical_TCGA_ESCC_EAC_STAD.xlsx`, `TCGA/mt_TCGA_RelMetafields.txt` |
| E2 | ACRG: fRMA-Normalisierung der GSE62254-CEL-Files; Klinik manuell bearbeitet | `ACRG/ACRG_GSE62254_fRMA_Dset.rds`, `ACRG/ACRG_Metadata_edited.xlsx` |
| E3 | Singapore: CEL-Normalisierung und Klinik-Supplement von GSE15459 | `other_cohorts/GSE15459_17042026_dset.rds` |
| E4 | Yonsei: Series Matrix GSE84426 + GSE84433. **Optional in R**: `REBUILD_YONSEI_GEO=TRUE` (siehe unten) | `other_cohorts/GSE84437_22052026_dset.rds` |
| E5 | CGS-Web-App: Upload der 120-Gen-Matrizen (`EXPORT_CGS_INPUT <- TRUE` in 01) und Download der Ergebnisse | `consensus/CGS_*.txt` |
| E6 | ARACNe-Netzwerkinferenz (TF-Regulons TCGA N=499, ACRG N=300) | `regulons/TCGA_N499_TF_network.rds`, `regulons/ACRG_N300_TF_network.rds` |

### Optional: Yonsei direkt aus GEO (E4)

```r
Sys.setenv(REBUILD_YONSEI_GEO = "TRUE")   # benötigt BiocManager::install("GEOquery")
source("paper/01_Data_Engineering.R")
```

Verarbeitung: `log2(x + 1)`, und je Gen die Probe mit dem höchsten Mittelwert.

Abgleich mit dem gespeicherten Datensatz:
* Klinik und Proben sind identisch.
* 24 598 von 25 124 Genen sind exakt identisch, die Median-Korrelation pro Gen ist 1.
* Danach weichen bei GSE84433 2 von 357 ACRG-Calls und 4 von 357 TCGA-Calls ab.

Für das Paper wird deshalb der gespeicherte Datensatz verwendet. Test: `Rscript paper/tests/test_yonsei_geo.R`.

## Tests

* `Rscript paper/tests/compare_exprData.R <neu> <referenz>`: vergleicht zwei `exprData`-Ordner.
* Validierung vom 04.12.2026, Neuaufbau mit 01 gegenüber dem vorherigen Stand:
  * TCGA und ACRG: alle 9 Spalten identisch. Expression bei ACRG identisch, bei TCGA Abweichung < 5·10⁻⁶ (Rundung beim Einlesen).
  * Singapore und Yonsei: Expression, Subtypen, Alter und OS identisch. Neu sind die harmonisierten Spalten, und bei Singapore `subtypeCGS`, das in der alten Datei fehlte.
  * Der vorherige Stand ist gesichert in `exprData/_backup_2026-12-04/`.

## Ordner

```
paper/
  00–05_*.R      Pipeline
  tests/         Validierungsskripte
  manuscript/    Quarto-Manuskript, references.bib, apa.csl
  output/        paperPlots.rds, Tabellen, QC, Logs
  exprData/  ARACNe/  VIPER/    generierte Daten (nicht in Git)
  archive/       ältere Entwürfe und Skizzen
```
