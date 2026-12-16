# 42: cross-sectional dependence and common correlated effects
#
# Year effects absorb common shocks that hit every country with the
# same weight. Shocks with country-specific weights (heterogeneous
# factor loadings) survive them and can bias the within estimates.
#   (i)  Pesaran's CD test (Pesaran 2015) on the residuals of the
#        country-effects FE, the two-way FE, the LSDV with the lagged
#        outcome, and on the shock implied by the reference System GMM
#        (LE - alpha*LE_{t-1} - x'beta, net of country and year
#        effects), with the mean absolute pairwise correlation;
#   (ii) the common correlated effects estimators of Pesaran (2006),
#        pooled (CCEP) and mean group (CCEMG), which add the
#        cross-section averages of the outcome and the regressors with
#        country-specific coefficients, in the static model and, for
#        the pooled estimator, with the lagged outcome. Each country
#        needs enough years to estimate its own loadings, so the CCE
#        models use the 95 countries with at least 15 years of data,
#        the subsample already used in the robustness checks; the
#        two-way FE and the reference System GMM are re-estimated on
#        the same subsample for comparison;
#   (iii) a simpler form of heterogeneous common shocks: the static
#        model with country effects and region-by-year effects, so
#        that each of the seven World Bank regions has its own common
#        shock in every year, on the full panel.
#
# Reads  data/ through build_panel()
# Writes output/42_cd_tests.csv, 42_cce.csv

source("00_common.R")
suppressPackageStartupMessages(library(plm))

X   <- c("log_GNI", "EDU_GROSS", "PUB", "OOP_share", "IMM_DPT", "SANITATION")
rhs <- paste(X, collapse = " + ")
fg  <- LE ~ lag(LE, 1) + log_GNI + EDU_GROSS + PUB + OOP_share +
            IMM_DPT + SANITATION | lag(LE, 2:5)

d  <- build_panel(year_max = 2024, zero_rule = "multiplicative")
pd <- pdata.frame(d, index = c("iso3c", "year"))

cd_row <- function(obj, label, sample) {
  cd <- suppressWarnings(pcdtest(obj, test = "cd"))
  ab <- suppressWarnings(pcdtest(obj, test = "absrho"))
  data.frame(sample = sample, residuals = label,
             CD = unname(cd$statistic), p = cd$p.value,
             mean_abs_rho = unname(ab$statistic), row.names = NULL)
}

gmm_shock <- function(dat, g) {
  b <- coef(g)
  dd <- dat %>% arrange(iso3c, year) %>% group_by(iso3c) %>%
    mutate(LE_l1 = ifelse(dplyr::lag(year) == year - 1,
                          dplyr::lag(LE), NA_real_)) %>%
    ungroup() %>% filter(!is.na(LE_l1))
  dd$u <- as.numeric(dd$LE - b["lag(LE, 1)"] * dd$LE_l1 -
                       as.matrix(dd[, X]) %*% b[X])
  dd$eps <- residuals(lm(u ~ factor(iso3c) + factor(year), data = dd))
  pdd <- pdata.frame(dd, index = c("iso3c", "year"))
  pdd$eps
}

# ---- (i) CD tests on the full panel -------------------------
m_fe1 <- plm(as.formula(paste("LE ~", rhs)), data = pd,
             model = "within", effect = "individual")
m_fe2 <- plm(as.formula(paste("LE ~", rhs)), data = pd,
             model = "within", effect = "twoways")
m_lsd <- plm(as.formula(paste("LE ~ lag(LE, 1) +", rhs)), data = pd,
             model = "within", effect = "twoways")
g_all <- pgmm(fg, data = pd, effect = "twoways", model = "twosteps",
              transformation = "ld", collapse = TRUE)

cd_all <- bind_rows(
  cd_row(m_fe1, "FE, country effects only", "full panel"),
  cd_row(m_fe2, "FE, country and year effects", "full panel"),
  cd_row(m_lsd, "LSDV with lagged outcome", "full panel"),
  cd_row(gmm_shock(d, g_all), "reference System GMM shock", "full panel"))

# ---- (ii) CCE on countries with at least 15 years -----------
keep <- d %>% count(iso3c) %>% filter(n >= 15) %>% pull(iso3c)
d15  <- d %>% filter(iso3c %in% keep)
p15  <- pdata.frame(d15, index = c("iso3c", "year"))
cat(sprintf("CCE subsample: %d countries, %d observations\n",
            length(keep), nrow(d15)))

f_st <- as.formula(paste("LE ~", rhs))
f_dy <- as.formula(paste("LE ~ lag(LE, 1) +", rhs))

fits <- list(
  "FE, country and year effects" =
    plm(f_st, data = p15, model = "within", effect = "twoways"),
  "CCE pooled, static" = pcce(f_st, data = p15, model = "p"),
  "CCE mean group, static" = pcce(f_st, data = p15, model = "mg"),
  "CCE pooled, lagged outcome" = pcce(f_dy, data = p15, model = "p"))
g15 <- pgmm(fg, data = p15, effect = "twoways", model = "twosteps",
            transformation = "ld", collapse = TRUE)

coef_rows <- function(m, label) {
  V <- if (inherits(m, "pgmm")) pgmm_vcov(m) else
       if (inherits(m, "pcce")) vcov(m) else
       plm::vcovHC(m, cluster = "group", method = "arellano")
  b <- coef(m)
  tt <- intersect(c("lag(LE, 1)", "PUB", "IMM_DPT"), names(b))
  data.frame(model = label, term = tt, beta = b[tt],
             se = sqrt(diag(V)[tt]), row.names = NULL)
}

cce <- bind_rows(
  lapply(names(fits), function(nm) coef_rows(fits[[nm]], nm)),
  coef_rows(g15, "reference System GMM")) %>%
  mutate(n_obs = nrow(d15), n_countries = length(keep),
         p = 2 * pnorm(-abs(beta / se)),
         lo90 = beta - qnorm(0.95) * se, hi90 = beta + qnorm(0.95) * se,
         ten_lo90 = 10 * lo90, ten_hi90 = 10 * hi90,
         tost_p = pmax(pnorm((beta - 0.0125) / se),
                       1 - pnorm((beta + 0.0125) / se)))

cd_15 <- bind_rows(
  cd_row(fits[["FE, country and year effects"]],
         "FE, country and year effects", "at least 15 years"),
  cd_row(gmm_shock(d15, g15), "reference System GMM shock",
         "at least 15 years"))

# ---- (iii) region-by-year effects, full panel ----------------
d$ry <- interaction(d$region, d$year, drop = TRUE)
pdr  <- pdata.frame(d, index = c("iso3c", "year"))
m_ry <- plm(as.formula(paste("LE ~", rhs, "+ ry")), data = pdr,
            model = "within", effect = "individual")
cce <- bind_rows(cce,
  coef_rows(m_ry, "FE, country and region-by-year effects") %>%
    mutate(n_obs = nrow(d), n_countries = n_distinct(d$iso3c),
           p = 2 * pnorm(-abs(beta / se)),
           lo90 = beta - qnorm(0.95) * se,
           hi90 = beta + qnorm(0.95) * se,
           ten_lo90 = 10 * lo90, ten_hi90 = 10 * hi90,
           tost_p = pmax(pnorm((beta - 0.0125) / se),
                         1 - pnorm((beta + 0.0125) / se))))

cd <- bind_rows(cd_all, cd_15)

cat("\n=== (i) Pesaran CD test on residuals ===\n")
print(cd %>% mutate(across(c(CD, mean_abs_rho), ~ round(.x, 3)),
                    p = signif(p, 3)))

cat("\n=== (ii) Public share and immunisation under CCE ===\n")
print(cce %>% mutate(across(c(beta, se, lo90, hi90), ~ round(.x, 4)),
                     across(c(ten_lo90, ten_hi90), ~ round(.x, 2)),
                     across(c(p, tost_p), ~ round(.x, 3))) %>%
        dplyr::select(model, n_obs, term, beta, se, p, ten_lo90, ten_hi90,
                      tost_p))

write.csv(cd,  file.path(OUT, "42_cd_tests.csv"), row.names = FALSE)
write.csv(cce, file.path(OUT, "42_cce.csv"), row.names = FALSE)
cat("\nwrote output/42_cd_tests.csv, 42_cce.csv\n")
