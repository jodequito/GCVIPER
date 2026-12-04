# Vergleicht neu erzeugte Paper-Datensätze (DE_OUT_DIR) mit einem Referenzordner.
# Aufruf: Rscript paper/tests/compare_exprData.R <neu_dir> <referenz_dir>
suppressPackageStartupMessages(library(Biobase))
args <- commandArgs(trailingOnly = TRUE)
new_dir <- args[1]; ref_dir <- args[2]

# Mapping Referenz-Rohspalten -> harmonisierte Spalten (alte Sing/Yon-Dateien)
legacy <- list(
        Sing   = c(Sex = "gender", Age = "age_surgery", OS_months = "os_mo",
                   OS_Status = "os_event"),
        Yonsei = c(Age = "age", OS_months = "os_time_mo", OS_Status = "os_censor")
)
norm_acrg <- function(x) dplyr::recode(as.character(x), "MSS/TP53-" = "MSS/TP53neg",
                                       "MSS/TP53+" = "MSS/TP53pos", "MSS/EMT" = "EMT")

for (f in list.files(ref_dir, pattern = "\\.rds$")) {
        cat("\n==", f, "\n")
        n <- readRDS(file.path(new_dir, f)); r <- readRDS(file.path(ref_dir, f))
        cat("  exprs identisch:      ", identical(exprs(n), exprs(r)), "\n")
        cat("  sampleNames identisch:", identical(sampleNames(n), sampleNames(r)), "\n")
        pn <- pData(n); pr <- pData(r)
        key <- if (grepl("Sing", f)) "Sing" else if (grepl("Yonsei", f)) "Yonsei" else ""
        map <- c(legacy[[key]], setNames(colnames(pn), colnames(pn)))
        for (v in colnames(pn)) {
                rv <- if (v %in% colnames(pr)) v else map[[v]]
                if (!rv %in% colnames(pr)) { cat(sprintf("  %-12s fehlt in Referenz\n", v)); next }
                a <- pn[[v]]; b <- pr[[rv]]
                if (grepl("subtypeACRG", v)) { a <- norm_acrg(a); b <- norm_acrg(b) }
                ok <- identical(as.character(a), as.character(b))
                cat(sprintf("  %-12s %s", v, if (ok) "identisch" else
                        sprintf("ABWEICHUNG (%d von %d)", sum(as.character(a) != as.character(b) |
                                xor(is.na(a), is.na(b)), na.rm = TRUE), length(a))), "\n")
        }
}
