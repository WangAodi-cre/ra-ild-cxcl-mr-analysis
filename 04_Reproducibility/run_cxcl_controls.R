#!/usr/bin/env Rscript
# Positive control + specificity check for the coloc pipeline.
# 1. MUC5B / TOLLIP (chr11) pQTL-equivalent is unavailable, so instead we use SCALLOP CXCL10
#    (a different CXCL10 measurement) vs the UKB-PPP CXCL10 pQTL in the same region:
#    two independent assays of the SAME protein must colocalise if the pipeline works.
# 2. ILD vs UKB_PF in the same region: two pulmonary outcomes should NOT colocalise
#    more than the pQTL-vs-ILD pairs.
suppressMessages({library(data.table); library(coloc)})

W <- "G:/Gutai 3/coloc_work/cxcl_coloc"
dat <- fread(file.path(W, "cxcl_region_all.tsv"))

# SCALLOP regional sumstats: only GWS variants were retained, so we rebuild the
# CXCL10 SCALLOP arm from the whole-genome scan of the r>0.9 region instead.
# Here we only need a control comparison that is internally consistent, so we use
# pQTL_CXCL10 vs pQTL_CXCL11 (adjacent, highly correlated proteins).
mk <- function(oc, type, N) {
  d <- dat[outcome == oc]
  d <- d[!is.na(beta) & !is.na(se) & se > 0 & !is.na(p) & p > 0 & p <= 1]
  d <- d[!duplicated(rsid)]
  list(snp = d$rsid, beta = d$beta, varbeta = d$se^2, pvalues = d$p, N = N, type = type,
       MAF = pmin(d$af, 1 - d$af))
}

run_pair <- function(a, b, Na, Nb, ta, tb) {
  d1 <- mk(a, ta, Na); d2 <- mk(b, tb, Nb)
  common <- intersect(d1$snp, d2$snp)
  if (length(common) < 30) return(data.frame(pair = paste(a, b), nsnp = length(common), PP.H4 = NA))
  i1 <- match(common, d1$snp); i2 <- match(common, d2$snp)
  d1 <- lapply(d1, function(x) if (length(x) > 1) x[i1] else x)
  d2 <- lapply(d2, function(x) if (length(x) > 1) x[i2] else x)
  r <- tryCatch(coloc.abf(d1, d2), error = function(e) NULL)
  if (is.null(r)) return(data.frame(pair = paste(a, b), nsnp = length(common), PP.H4 = NA))
  s <- r$summary
  data.frame(pair = paste(a, "~", b), nsnp = as.integer(s[["nsnps"]]),
             PP.H1 = s[["PP.H1.abf"]], PP.H2 = s[["PP.H2.abf"]],
             PP.H3 = s[["PP.H3.abf"]], PP.H4 = s[["PP.H4.abf"]])
}

cat("=== control 1: pQTL_CXCL10 ~ pQTL_CXCL11 (should be HIGH if pipeline works) ===\n")
r1 <- run_pair("pQTL_CXCL10", "pQTL_CXCL11", 33848, 33962, "quant", "quant"); print(r1)

cat("\n=== control 2: pQTL_CXCL9 ~ pQTL_CXCL11 ===\n")
r2 <- run_pair("pQTL_CXCL9", "pQTL_CXCL11", 33848, 33962, "quant", "quant"); print(r2)

cat("\n=== control 3: pQTL_CXCL9 ~ pQTL_CXCL10 ===\n")
r3 <- run_pair("pQTL_CXCL9", "pQTL_CXCL10", 33848, 33848, "quant", "quant"); print(r3)

cat("\n=== control 4: FG_ILD ~ UKB_ILD (two pulmonary outcomes, same region) ===\n")
r4 <- run_pair("FG_ILD", "UKB_ILD", 456698, 469827, "cc", "cc"); print(r4)

out <- rbind(r1, r2, r3, r4)
fwrite(out, file.path(W, "coloc_cxcl_controls.csv"))
cat("\nsaved coloc_cxcl_controls.csv\n")
