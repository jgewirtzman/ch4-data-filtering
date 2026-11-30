# ============================================================================
# 26_linear_fit_sensitivity.R — Stem results with the straight-line fit in place of the
#                               model goFlux selected (Supplement Table S6)
#
# goFlux (best.flux) selected the Hutchinson-Mosier model for 80 % of stem closures. Here the
# stem summaries and the shifts caused by each removal rule and by zeroing are recomputed
# with every closure's straight-line (LM) flux and LM R2. The MDF does not depend on the fit.
#
# Loads:  outputs/03_mdf_results.RData
# Writes: outputs/26_linear_fit_sensitivity.csv
# ============================================================================

source("scripts/00_setup.R")
e <- new.env(); load(file.path(output_dir, "03_mdf_results.RData"), envir = e); df <- e$df

pct <- function(a, b) 100 * (a / b - 1)
one <- function(f, r2, d) {
  below <- !is.na(d$CH4_MDF_ref) & abs(f) < d$CH4_MDF_ref
  m <- mean(f)
  c(n = length(f), mean = m, median = median(f), below_mdf = 100 * mean(below),
    remove_mdf = pct(mean(f[!below]), m), zero_mdf = pct(mean(ifelse(below, 0, f)), m),
    remove_r2 = pct(mean(f[r2 > 0.5]), m), remove_p = pct(mean(f[d$CH4_LM_p < 0.05]), m))
}
out <- bind_rows(lapply(split(df, df$inst_label), function(d) bind_rows(
  c(analyzer = d$inst_label[1], fit = "Selected model", one(d$CH4_flux_nmolpm2ps, d$CH4_r2, d)),
  c(analyzer = d$inst_label[1], fit = "Straight line",  one(d$CH4_LM_flux, d$CH4_LM_r2, d)))))
out <- out %>% mutate(across(-c(analyzer, fit), as.numeric),
                      hm_share = rep(sapply(split(df, df$inst_label), function(d) 100 * mean(d$CH4_model == "HM")), each = 2))
write.csv(out, file.path(output_dir, "26_linear_fit_sensitivity.csv"), row.names = FALSE)
print(out, width = 200)
