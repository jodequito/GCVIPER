# VIPER-GC – Paper-Pipeline

Alle Skripte werden aus dem **Projekt-Root** ausgeführt (RStudio-Projekt `GC_Analysis.Rproj` öffnen).
Jedes Skript lädt zuerst `paper/00_Setup.R` (Pakete, Pfade `PATHS`/`FILES`, Seed).

## Ablauf

| Nr. | Skript | Input | Output |
|---|---|---|---|
| 00 | `00_Setup.R` | – | `PATHS`, `FILES`, Seed |
| 01 | `01_Data_Engineering.R` | `rawData/` | `exprData/*.rds` (4 Magen-Kohorten + BRCA), `output/01_*` |
| 02 | `02_Functions_Paper.R` | – | Funktionen für 03–05 |
| 03 | `03_msViper_Paper.R` | `exprData/`, `rawData/regulons` | `VIPER/*.rds`, große Objekte in `PATHS$msviper_big` |
| 04 | `04_Figures_Tables_Paper.R` | `exprData/`, `VIPER/`, `msviper_big`, `rawData/cells`, `rawData/signatures` | `output/paperPlots.rds` (Tab. 1, Fig. 1–7) |
| 05 | `05_Drafts.R` | beliebig | Spielwiese für Exploration und neue Plots, kein Teil der Pipeline |
| – | `manuscript/*.qmd` | `output/paperPlots.rds` | Manuskript (HTML/PDF/DOCX) |

Große msVIPER-Objekte (mehrere GB) liegen außerhalb von OneDrive, standardmäßig `C:/msVIPER_Big`.
Auf einem anderen Rechner per Umgebungsvariable setzen: `Sys.setenv(MSVIPER_BIG = "D:/...")`.

### Gliederung von 04

| Abschnitt | Paper | Objekt in `paperPlots` |
|---|---|---|
| Kap. 1 | Tabelle 1, Fig. 1 (Sankey) | `T01_Table1`, `fig1_sankeys` |
| Kap. 2 | Überleben nach Subtyp | `T03_clinical_survival` |
| Kap. 3 | Fig. 3 (msVIPER-Meta-Analyse, Regulon-ORA) | `fig3_1` |
| Kap. 4 | Fig. 4 (VIPER Bulk + CCLE, Korrelationen) | `fig4`, `fig4a` |
| Fig. 5 | ZCCHC24 und Überleben | `fig5` |
| Fig. 6 | Synergie-Partner, EMT-Zielgene | `fig6` |
| Fig. 7 | Cross-Cancer TCGA-BRCA | `fig7_BRCA` |

### Bekannte Lücken in 04 (Stand 04.12.2026)

* 04 ist ein zusammengeführter Arbeitsstand und noch nicht in einem Durchlauf getestet. Kapitel 1 läuft.
* **Fig. 6B**: Das Objekt `df_panel_b` wird in keinem gespeicherten Skript erzeugt. Die Abbildung in
  `paperPlots.rds` stammt aus einer interaktiven Session und kann aktuell nicht aus dem Code neu erzeugt werden.
* `View()`-Aufrufe und Zwischen-Plots sind noch im Code und sollten vor einem Batch-Lauf entfernt werden.

## Paper-Datensätze (Output von 01)

| Datei | Kohorte | Proben | Gene |
|---|---|---|---|
| `dsetTCGA_subtypes_N499.rds` | TCGA STAD + EAC (für die Analysen: EAC ausgeschlossen, N=420) | 499 | 16 752 |
| `dsetACRG_subtypes_N300.rds` | ACRG GSE62254 | 300 | 22 185 |
| `dsetYonsei_subtypes_N357_GSE84433.rds` | Yonsei GSE84433 (Subserie von GSE84437) | 357 | 25 125 |
| `dsetSing_subtypes_N192_GSE15459.rds` | Singapore GSE15459 | 192 | 23 521 |
| `dsetBRCA_N1082.rds` | TCGA-BRCA | 1082 | 20 518 |

* **Magen**: `Sex, AJCC, Age, OS_months, OS_Status, Lauren, subtypeACRG, subtypeTCGA, subtypeCGS`
* **BRCA**: `Sex, AJCC, Age, OS_months, OS_Status, Histology, CancerType, subtypePAM50`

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
  * GEO enthält kein AJCC-Stadium und keine Lauren-Klassifikation. AJCC wird vereinfacht aus pT/pN abgeleitet (ohne M).

## Externe Vorstufen (nicht in R reproduziert)

Die Ergebnisdateien liegen in `rawData/`; Details stehen in `rawData/README.md`.

| ID | Schritt |
|---|---|
| E1 | TCGA STAD/ESCA: Download der RSEM-Matrix und Klinik von cBioPortal, Supplement der Nature-2017-Publikation |
| E2 | ACRG GSE62254: fRMA-Normalisierung der CEL-Files, Klinik manuell bearbeitet |
| E3 | Singapore GSE15459: CEL-Normalisierung und Klinik-Supplement |
| E4 | Yonsei GSE84426 + GSE84433: Series Matrix, log2(x+1), Probe mit höchstem Mittelwert je Gen (Rebuild aus GEO nur zu ca. 98 % identisch, daher fest übernommen) |
| E5 | CGS-Web-App: Upload der 120-Gen-Matrizen (`EXPORT_CGS_INPUT <- TRUE` in 01) und Download der Ergebnisse |
| E6 | ARACNe-Netzwerkinferenz (TCGA N=499, ACRG N=300, BRCA N=1082) |
| E7 | TCGA-BRCA: Download von cBioPortal |
| E8 | CCLE-Zelllinien: Aufbereitung und CGS/Tan-Klassifikation (`scripts/11_Cell_Lines_test.R`) |

## Tests

* `Rscript paper/tests/compare_exprData.R <neu> <referenz>`: vergleicht zwei `exprData`-Ordner.
* Validierung vom 04.12.2026, Neuaufbau mit 01 gegenüber dem vorherigen Stand:
  * TCGA und ACRG: alle Spalten identisch. Expression bei ACRG identisch, bei TCGA Abweichung < 5·10⁻⁶ (Rundung beim Einlesen).
  * Singapore und Yonsei: Expression, Subtypen, Alter und OS identisch. Neu sind die harmonisierten Spalten, und bei Singapore `subtypeCGS`, das in der alten Datei fehlte.
  * BRCA: Expression und alle 7 Spalten identisch mit `data/other_cohorts/BRCA/BRCA_eset_clean2.rds`.
  * Der vorherige Stand ist gesichert in `exprData/_backup_2026-12-04/`.

## Ordner

```
paper/
  00–05_*.R      Pipeline (05 = Entwürfe)
  rawData/       Eingabedateien (nicht in Git, siehe rawData/README.md)
  exprData/      harmonisierte Datensätze (Output 01, nicht in Git)
  VIPER/         kleine msVIPER-Objekte (Output 03, nicht in Git)
  output/        paperPlots.rds, Tabelle 1, QC, Logs
  manuscript/    Quarto-Manuskript, references.bib, apa.csl
  tests/         Validierungsskripte
  archive/       ältere Entwürfe (darft.R: Inhalt in 04 übernommen)
```
