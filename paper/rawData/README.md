# rawData – Eingabedateien der Paper-Pipeline

Hier liegen nur die Dateien, die `01_Data_Engineering.R`, `03` und `04` tatsächlich lesen (ca. 660 MB).
Sie werden nicht versioniert, nur dieses README ist in Git. Kopiert aus `data/` am 04.12.2026.

| Datei | Herkunft | Schritt |
|---|---|---|
| `TCGA/RSEM-STAD-EAC-16752x499.txt` | cBioPortal: TCGA STAD + ESCA (EAC), RSEM, 499 Tumoren | E1 |
| `TCGA/STAD_N440_cBioPortal_data_clinical_{sample,patient}.txt` | cBioPortal STAD PanCancer Atlas | E1 |
| `TCGA/ESCA_N182_cBioPortal_data_clinical_{sample,patient}.txt` | cBioPortal ESCA PanCancer Atlas | E1 |
| `TCGA/Clinical_TCGA_ESCC_EAC_STAD.xlsx` | Supplement TCGA Nature 2017 (Ösophagus/Magen), Spalte `Gastric_classification` | E1 |
| `ACRG/ACRG_GSE62254_fRMA_Dset.rds` | GSE62254, CEL-Files fRMA-normalisiert, Gen-Symbole (N=300) | E2 |
| `ACRG/ACRG_Metadata_edited.xlsx` | ACRG-Klinik (Cristescu 2015), manuell bearbeitet | E2 |
| `Singapore/GSE15459_17042026_dset.rds` | GSE15459, CEL-normalisiert, Klinik aus dem GEO-Supplement (N=192) | E3 |
| `Yonsei/GSE84437_22052026_dset.rds` | Series Matrix GSE84426 + GSE84433, log2(x+1), Gen-Symbole (N=433) | E4 |
| `consensus/CGS_{TCGA,ACRG,Sing,Yon}.txt` | CGS-Web-App (Jeong et al., Mol Cancer 2023), Ergebnis-Download | E5 |
| `regulons/{TCGA_N499,ACRG_N300,BRCA_N1082}_TF_network.rds` | ARACNe-Netzwerke, als viper-Regulon | E6 |
| `BRCA/RSEM-BRCA-20518x1082.txt`, `BRCA/BRCA_Clinical_N1082.tsv` | cBioPortal TCGA-BRCA PanCancer Atlas | E7 |
| `cells/dsetCCLC_CGS_classified.rds` | CCLE, 52 STAD/EAC-Zelllinien, CGS- und Tan-NTP-klassifiziert (Fig. 4) | E8 |
| `signatures/Tan_2014_Epi_Mes.txt` | Epithel-/Mesenchym-Signatur nach Tan et al. 2014 (Fig. 6) | – |

Die Mapping-Tabellen (Lauren, ICD-10-Lokalisation, Feldauswahl) und die 120-Gen-Liste
für die CGS-Web-App sind direkt im Code von `01_Data_Engineering.R` hinterlegt.
