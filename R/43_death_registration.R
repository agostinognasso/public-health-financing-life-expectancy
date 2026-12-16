# 43: countries whose life expectancy rests on registered deaths
#
# In countries without complete death registration annual life
# expectancy is a model-based estimate of the United Nations,
# smoothed across years. This script splits the panel by the
# completeness of death registration and re-estimates the reference
# System GMM and the two-way static FE in each group.
#
# SP.REG.DTHS.ZS  completeness of death registration with
#                 cause-of-death information (% of deaths)
# A country is classed as having complete registration if the median
# of its reported values over 2000-2024 is at least 90%, the usual
# threshold for complete registration (Mikkelsen et al. 2015); a
# country with no reported value is classed with the others. The
# classification is fixed over time, so it does not follow the
# outcome.
#
# Reads  data/wdi_death_registration.rds (downloaded through WDI if
#        missing), and data/ through build_panel()
# Writes output/43_registration_groups.csv, 43_registration.csv,
#        43_registration_longrun.csv (90% Fieller set for the public
#        share, read by script 39), 43_registration_compare.csv (what
#        sets the precision in each group) and 43_registration_diff.csv
#        (test of equal coefficients on the public share)
#
# The two groups share no country, so their System GMM estimates are
# independent and the difference between them has variance
# se_1^2 + se_2^2. The comparison also reports, for each group, the
# quantities that set the standard error of the coefficient: the number
# of observations, the within-country variation of the public share
# net of year effects, and the standard deviation of the shock to life
# expectancy implied by the group's own estimates, net of country and
# year effects, as in script 41.

source("00_common.R")
suppressPackageStartupMessages(library(plm))

CACHE <- file.path(DATA, "wdi_death_registration.rds")
if (file.exists(CACHE)) {
  w <- readRDS(CACHE); cat("using cached WDI extract\n")
} else {
  cat("downloading from World Bank Open Data ...\n")
  suppressPackageStartupMessages(library(WDI))
  w <- WDI(country = "all", indicator = c(DREG = "SP.REG.DTHS.ZS"),
           start = 2000, end = 2024, extra = FALSE)
  saveRDS(w, CACHE)
}

d <- build_panel(year_max = 2024, zero_rule = "multiplicative")

reg <- w %>% filter(!is.na(iso3c), !is.na(DREG)) %>%
  group_by(iso3c) %>%
  summarise(dreg_median = median(DREG), dreg_years = n(),
            .groups = "drop")

grp <- d %>% distinct(iso3c, region) %>%
  left_join(reg, by = "iso3c") %>%
  mutate(complete = !is.na(dreg_median) & dreg_median >= 90)

cat("=== Classification of the panel countries ===\n")
cat(sprintf("countries with a reported value: %d of %d\n",
            sum(!is.na(grp$dreg_median)), nrow(grp)))
cat(sprintf("complete registration (median >= 90%%): %d\n",
            sum(grp$complete)))
print(table(grp$region, grp$complete))

d <- d %>% left_join(grp %>% dplyr::select(iso3c, complete),
                     by = "iso3c")

X   <- c("log_GNI", "EDU_GROSS", "PUB", "OOP_share", "IMM_DPT", "SANITATION")
rhs <- paste(X, collapse = " + ")
fg  <- LE ~ lag(LE, 1) + log_GNI + EDU_GROSS + PUB + OOP_share +
            IMM_DPT + SANITATION | lag(LE, 2:5)

fit_group <- function(dd, label) {
  pd <- pdata.frame(dd, index = c("iso3c", "year"))
  g  <- pgmm(fg, data = pd, effect = "twoways", model = "twosteps",
             transformation = "ld", collapse = TRUE)
  fe <- plm(as.formula(paste("LE ~", rhs)), data = pd,
            model = "within", effect = "twoways")
  bg <- coef(g); Vg <- pgmm_vcov(g)
  coef_rows[[label]] <<- bg
  Vf <- plm::vcovHC(fe, cluster = "group", method = "arellano")
  L90 <- longrun(bg, Vg, "lag(LE, 1)", level = 0.90)
  L90 <- L90[L90$term == "PUB", ]
  lr_rows[[label]] <<- data.frame(group = label, n_obs = nrow(dd),
    n_countries = n_distinct(dd$iso3c), beta = bg[["PUB"]],
    se = sqrt(Vg["PUB", "PUB"]), alpha = bg[["lag(LE, 1)"]],
    fieller90_lo = L90$fieller_lo, fieller90_hi = L90$fieller_hi,
    fieller90_type = L90$fieller_type, row.names = NULL)
  ar2 <- tryCatch(mtest(g, order = 2)$p.value, error = function(e) NA)
  hj  <- tryCatch(sargan(g)$p.value, error = function(e) NA)
  bind_rows(
    data.frame(model = "reference System GMM",
               term = c("lag(LE, 1)", "PUB", "IMM_DPT"),
               beta = bg[c("lag(LE, 1)", "PUB", "IMM_DPT")],
               se = sqrt(diag(Vg)[c("lag(LE, 1)", "PUB", "IMM_DPT")]),
               ar2_p = ar2, hansen_p = hj, row.names = NULL),
    data.frame(model = "FE, country and year effects",
               term = c("PUB", "IMM_DPT"),
               beta = coef(fe)[c("PUB", "IMM_DPT")],
               se = sqrt(diag(Vf)[c("PUB", "IMM_DPT")]),
               ar2_p = NA, hansen_p = NA, row.names = NULL)) %>%
    mutate(group = label, n_obs = nrow(dd),
           n_countries = n_distinct(dd$iso3c), .before = 1)
}

lr_rows <- list(); coef_rows <- list()
res <- bind_rows(
  fit_group(d %>% filter(complete),  "complete registration"),
  fit_group(d %>% filter(!complete), "incomplete or not reported")) %>%
  mutate(p = 2 * pnorm(-abs(beta / se)),
         ten_lo90 = 10 * (beta - qnorm(0.95) * se),
         ten_hi90 = 10 * (beta + qnorm(0.95) * se),
         tost_p = pmax(pnorm((beta - 0.0125) / se),
                       1 - pnorm((beta + 0.0125) / se)))

# within-country SD of the annual change in life expectancy, a
# measure of how smooth the series are in each group
sm <- d %>% arrange(iso3c, year) %>% group_by(iso3c) %>%
  mutate(dLE = ifelse(dplyr::lag(year) == year - 1,
                      LE - dplyr::lag(LE), NA_real_)) %>%
  ungroup() %>% filter(!is.na(dLE), year <= 2019) %>%
  group_by(complete) %>%
  summarise(sd_dLE_2000_2019 = sd(dLE), .groups = "drop")
cat("\n=== SD of the annual change in life expectancy, 2000-2019 ===\n")
print(sm)

cat("\n=== Public share and immunisation by registration group ===\n")
print(res %>% mutate(across(c(beta, se), ~ round(.x, 4)),
                     across(c(ten_lo90, ten_hi90), ~ round(.x, 2)),
                     across(c(p, tost_p, ar2_p, hansen_p), ~ round(.x, 3))) %>%
        dplyr::select(group, n_obs, n_countries, model, term, beta, se, p,
                      ten_lo90, ten_hi90, tost_p, ar2_p, hansen_p))

# ---- comparison of the two groups ---------------------------
two_way <- function(y, dd) unname(resid(lm(y ~ factor(dd$iso3c) + factor(dd$year))))

compare_group <- function(flag, label) {
  bg <- coef_rows[[label]]
  dd <- d %>% filter(complete == flag) %>% arrange(iso3c, year) %>%
    group_by(iso3c) %>%
    mutate(LE_l1 = ifelse(dplyr::lag(year) == year - 1,
                          dplyr::lag(LE), NA_real_),
           PUB_dm = PUB - mean(PUB)) %>%
    ungroup()
  sd_within <- sd(dd$PUB_dm)
  ds <- dd %>% filter(!is.na(LE_l1))
  shock <- ds$LE - bg[["lag(LE, 1)"]] * ds$LE_l1 -
    as.vector(as.matrix(ds[, X]) %*% bg[X])
  data.frame(group = label, n_obs = nrow(dd),
             n_countries = n_distinct(dd$iso3c),
             mean_PUB = mean(dd$PUB),
             sd_PUB_within = sd_within,
             sd_PUB_twoway = sd(two_way(ds$PUB, ds)),
             sigma_eps = sd(two_way(shock, ds)),
             n_obs_shock = nrow(ds))
}
cmp <- bind_rows(compare_group(TRUE,  "complete registration"),
                 compare_group(FALSE, "incomplete or not reported")) %>%
  left_join(sm %>% mutate(group = ifelse(complete, "complete registration",
                                         "incomplete or not reported")) %>%
              dplyr::select(group, sd_dLE_2000_2019), by = "group")
cat("\n=== What sets the precision in each group ===\n")
print(cmp %>% mutate(across(where(is.numeric), ~ round(.x, 4))))

pb <- res %>% filter(model == "reference System GMM", term == "PUB")
b1 <- pb$beta[pb$group == "complete registration"]
s1 <- pb$se[pb$group == "complete registration"]
b2 <- pb$beta[pb$group == "incomplete or not reported"]
s2 <- pb$se[pb$group == "incomplete or not reported"]
dif <- data.frame(term = "PUB", beta_complete = b1, beta_incomplete = b2,
                  diff = b1 - b2, se_diff = sqrt(s1^2 + s2^2)) %>%
  mutate(z = diff / se_diff, p = 2 * pnorm(-abs(z)),
         ten_diff_lo90 = 10 * (diff - qnorm(0.95) * se_diff),
         ten_diff_hi90 = 10 * (diff + qnorm(0.95) * se_diff),
         se_ratio = s1 / s2)
cat("\n=== Test of equal coefficients on the public share ===\n")
print(dif %>% mutate(across(where(is.numeric), ~ round(.x, 4))))
write.csv(cmp, file.path(OUT, "43_registration_compare.csv"), row.names = FALSE)
write.csv(dif, file.path(OUT, "43_registration_diff.csv"), row.names = FALSE)

write.csv(grp, file.path(OUT, "43_registration_groups.csv"),
          row.names = FALSE)
write.csv(res, file.path(OUT, "43_registration.csv"), row.names = FALSE)
lr <- bind_rows(lr_rows)
cat("\n=== Long run, public share, 90% Fieller sets ===\n")
print(lr %>% mutate(across(where(is.numeric), ~ round(.x, 4))))
write.csv(lr, file.path(OUT, "43_registration_longrun.csv"),
          row.names = FALSE)
cat("\nwrote output/43_registration_groups.csv, 43_registration.csv,",
    "43_registration_longrun.csv, 43_registration_compare.csv,",
    "43_registration_diff.csv\n")
