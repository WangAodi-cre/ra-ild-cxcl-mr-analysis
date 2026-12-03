#!/usr/bin/env Rscript
# Step 3: coloc.abf for the chr4 CXCL cluster.
# Pairs:  pQTL(CXCL9/10/11, UKB-PPP cis)  x  (FG_ILD | UKB_ILD | UKB_PF)
# Region: chr4 75.5-77.2 Mb (GRCh38). SNP sets aligned by rsID.
suppressMessages({library(data.table); library(coloc)})

W   <- "G:/Gutai 3/coloc_work/cxcl_coloc"
dat <- fread(file.path(W, "cxcl_region_all.tsv"))
dat <- dat[!is.na(rsid) & rsid != "" & !is.na(p) & p > 0 & p <= 1]
dat[, n := .N, by = outcome]
cat("regional row counts:\n"); print(dcast(dat[, .N, by = outcome], . ~ outcome, value.var = "N"))

# N (sample size) per dataset -- required by coloc for the ABF Bayes factor
NS <- c(FG_ILD = 450337 + 6361,      # FinnGen R13 ILD_ENDPOINTS approx; refined below
        UKB_ILD = 469827, UKB_PF = 469827,
        pQTL_CXCL9 = 33848, pQTL_CXCL10 = 33848, pQTL_CXCL11 = 33962)

mk <- function(oc, type) {
  d <- dat[outcome == oc]
  setnames(d, c("beta", "se", "p", "af"), c("beta", "se", "p", "af"), skip_absent = TRUE)
  d <- d[!is.na(beta) & !is.na(se) & se > 0]
  d <- d[!duplicated(rsid)]
  out <- list(snp = d$rsid, beta = d$beta, varbeta = d$se^2, pvalues = d$p,
              N = NS[[oc]], type = type,
              MAF = if ("af" %in% names(d)) pmin(d$af, 1 - d$af) else NULL)
  out
}

pairs <- expand.grid(pqtl = c("pQTL_CXCL9", "pQTL_CXCL10", "pQTL_CXCL11"),
                     outcome = c("FG_ILD", "UKB_ILD", "UKB_PF"),
                     stringsAsFactors = FALSE)

res <- data.frame()
for (i in seq_len(nrow(pairs))) {
  pq <- pairs$pqtl[i]; oc <- pairs$outcome[i]
  d1 <- mk(pq, "quant"); d2 <- mk(oc, "cc")
  common <- intersect(d1$snp, d2$snp)
  if (length(common) < 30) {
    res <- rbind(res, data.frame(pqtl = pq, outcome = oc, nsnp = length(common),
                                 PP.H0 = NA, PP.H1 = NA, PP.H2 = NA, PP.H3 = NA, PP.H4 = NA,
                                 note = "too few shared SNPs"))
    next
  }
  d1 <- d1; d2 <- d2
  idx1 <- match(common, d1$snp); idx2 <- match(common, d2$snp)
  d1 <- lapply(d1, function(x) if (length(x) == length(common) || length(x) > 1) x[idx1] else x)
  d2 <- lapply(d2, function(x) if (length(x) == length(common) || length(x) > 1) x[idx2] else x)
  r <- tryCatch(coloc.abf(d1, d2), error = function(e) NULL)
  if (is.null(r)) {
    res <- rbind(res, data.frame(pqtl = pq, outcome = oc, nsnp = length(common),
                                 PP.H0 = NA, PP.H1 = NA, PP.H2 = NA, PP.H3 = NA, PP.H4 = NA,
                                 note = "coloc error"))
    next
  }
  s <- r$summary
  res <- rbind(res, data.frame(pqtl = pq, outcome = oc, nsnp = as.integer(s[["nsnps"]]),
                               PP.H0 = s[["PP.H0.abf"]], PP.H1 = s[["PP.H1.abf"]],
                               PP.H2 = s[["PP.H2.abf"]], PP.H3 = s[["PP.H3.abf"]],
                               PP.H4 = s[["PP.H4.abf"]], note = ""))
}

print(res)
fwrite(res, file.path(W, "coloc_cxcl_results.csv"))
cat("\nsaved coloc_cxcl_results.csv\n")

# regional signal inventory: is there ANY signal on the outcome side?
inv <- dat[, .(nsnp = .N, min_p = min(p), n_gws = sum(p < 5e-8), n_p1e4 = sum(p < 1e-4)), by = outcome]
print(inv)
fwrite(inv, file.path(W, "coloc_cxcl_inventory.csv"))
