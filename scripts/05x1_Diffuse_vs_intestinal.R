library(viper)

# ==============================================================================
# 1. ACRG Dataset (dsetA)
# ==============================================================================

# Calculate signature: diffuse vs. other subtypes
sigA_dvi <- rowTtest(dsetA, "lauren", "diffuse", c("intestinal", "mixed", "NOS"))
sigA_dvi <- (qnorm(sigA_dvi$p.value/2, lower.tail = FALSE) * sign(sigA_dvi$statistic))[, 1]

# Generate null model via permutations (diffuse vs. intestinal)
nmA_dvi  <- ttestNull(dsetA, "lauren", "diffuse", "intestinal", per = 200)

# Run msVIPER analysis
msA_dvi  <- msviper(sigA_dvi, regA, nmA_dvi)


# ==============================================================================
# 2. Sing2 Dataset (dsetSing2)
# ==============================================================================

# Calculate signature: Diffuse vs. other subtypes (capitalized)
sigSing2_dvi <- rowTtest(dsetSing2, "lauren", "Diffuse", c("Intestinal", "Mixed"))
sigSing2_dvi <- (qnorm(sigSing2_dvi$p.value/2, lower.tail = FALSE) * sign(sigSing2_dvi$statistic))[, 1]

# Generate null model via permutations (Diffuse vs. Intestinal)
nmSing2_dvi  <- ttestNull(dsetSing2, "lauren", "Diffuse", "Intestinal", per = 200)

# Run msVIPER analysis (ensure regSing2 matches your network object)
msSing2_dvi  <- msviper(sigSing2_dvi, regT, nmSing2_dvi)


# ==============================================================================
# 3. TCGA Dataset (dsetT)
# ==============================================================================

# Calculate signature: GAC Diffuse vs. other subtypes
sigT_dvi <- rowTtest(dsetT, "LAUREN", "GAC Diffuse", c("GAC Intestinal", "GAC NOS", "EAC"))
sigT_dvi <- (qnorm(sigT_dvi$p.value/2, lower.tail = FALSE) * sign(sigT_dvi$statistic))[, 1]

# Generate null model via permutations (GAC Diffuse vs. GAC Intestinal)
nmT_dvi  <- ttestNull(dsetT, "LAUREN", "GAC Diffuse", "GAC Intestinal", per = 200)

# Run msVIPER analysis (ensure regT matches your network object)
msT_dvi  <- msviper(sigT_dvi, regT, nmT_dvi)

msSing2_dvi$es$nes["ZCCHC24"]
msDiffuse <- list (
  ACRG = msA_dvi,
  Sing2 = msSing2_dvi,
  TCGA = msT_dvi
)
msSummaryDiffuse <- combine_msviper_stouffer_final(msDiffuse, 
                                                   cohort_sizes = c(ACRG = 300, 
                                                                    Sing2 = 192,
                                                                    TCGA = 499), 
                                                   min_cohorts = 2)
View(msSummaryDiffuse)
top_Diffuse <- calculate_meta_score(
        table1 = msSummaryDiffuse,
        table2 = msSummary_Surv,
        name1 = "Diffuse",
        name2 = "Survival",
        fdr_cutoff = 0.2
)
view(top_Diffuse)
# 1. Plot für Diffuse vs Survival erzeugen
p_diffuse <- plot_meta_scatter_4q(top_Diffuse, top_n = 5)
print(p_diffuse)
sigT_dvi
msGS$TCGA$signature
