# Testet build_yonsei_from_geo() aus 01_Data_Engineering.R gegen den gespeicherten
# Yonsei-Datensatz. Aufruf aus dem Projekt-Root: Rscript paper/tests/test_yonsei_geo.R [destdir]
source("paper/00_Setup.R")
din  <- function(...) file.path(PATHS$data, ...)
expr <- parse("paper/01_Data_Engineering.R")
fun  <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                       identical(e[[2]], as.name("build_yonsei_from_geo")), expr)[[1]]
eval(fun)

args <- commandArgs(trailingOnly = TRUE)
new  <- if (length(args)) build_yonsei_from_geo(args[1]) else build_yonsei_from_geo()
ref  <- readRDS(din("other_cohorts", "GSE84437_22052026_dset.rds"))

cat("Proben identisch (Reihenfolge):", identical(colnames(new), colnames(ref)), "\n")
for (v in setdiff(colnames(pData(ref)), "array_id"))
        cat(sprintf("  %-14s %s\n", v, identical(as.character(new[[v]]), as.character(ref[[v]]))))
g <- intersect(rownames(new), rownames(ref))
d <- abs(exprs(new)[g, colnames(ref)] - exprs(ref)[g, ])
cat("Gene neu/ref/gemeinsam:", nrow(new), nrow(ref), length(g), "\n")
cat("Gene exakt identisch:  ", sum(rowSums(d > 1e-6) == 0), "\n")
cat("Median Gen-Korrelation:", median(sapply(g, function(x)
        cor(exprs(new)[x, colnames(ref)], exprs(ref)[x, ]))), "\n")
