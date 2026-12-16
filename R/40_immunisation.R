# 40: the immunisation coefficient by end year of the panel
#
# In the reference System GMM on 2000-2024 immunisation is the only
# driver distinguishable from zero (P = 0.008). This script asks
# whether that result depends on the pandemic years:
#   (i)  the reference System GMM re-estimated with every end year
#        from 2018 to 2024, all drivers reported;
#   (ii) the static two-way FE and the LSDV with the lagged outcome on
#        2000-2019 and 2000-2024, for immunisation;
#   (iii) across countries, the change in DPT coverage and the change
#        in life expectancy between 2019 and 2021, the trough of the
#        pandemic, and the same pair of changes between 2017 and 2019
#        as a pre-pandemic benchmark. Year effects remove the common
#        part of both changes; what they leave is the country-specific
#        co-movement that enters the within-country coefficient.
#
# Reads  data/ through build_panel()
# Writes output/40_imm_endyear.csv, 40_imm_static.csv,
#        40_imm_pandemic_changes.csv

source("00_common.R")
suppressPackageStartupMessages(library(plm))

X  <- c("log_GNI", "EDU_GROSS", "PUB", "OOP_share", "IMM_DPT", "SANITATION")
fg <- LE ~ lag(LE, 1) + log_GNI + EDU_GROSS + PUB + OOP_share +
           IMM_DPT + SANITATION | lag(LE, 2:5)

# ---- (i) reference System GMM by end year ------------------
by_end <- lapply(2018:2024, function(ymax) {
  d  <- build_panel(year_max = ymax, zero_rule = "multiplicative")
  pd <- pdata.frame(d, index = c("iso3c", "year"))
  m  <- pgmm(fg, data = pd, effect = "twoways", model = "twosteps",
             transformation = "ld", collapse = TRUE)
  b <- coef(m); V <- pgmm_vcov(m)
  keep <- c("lag(LE, 1)", X)
  data.frame(end_year = ymax, n_obs = nrow(d),
             n_countries = n_distinct(d$iso3c),
             term = keep, beta = b[keep], se = sqrt(diag(V)[keep]),
             row.names = NULL)
}) %>% bind_rows() %>%
  mutate(z = beta / se, p = 2 * pnorm(-abs(z)),
         lo = beta - 1.96 * se, hi = beta + 1.96 * se)

cat("=== Reference System GMM by end year: immunisation and public share ===\n")
print(by_end %>% filter(term %in% c("IMM_DPT", "PUB", "lag(LE, 1)")) %>%
        mutate(across(c(beta, se, lo, hi), ~ round(.x, 4)),
               p = round(p, 3)) %>%
        dplyr::select(end_year, n_obs, term, beta, se, p, lo, hi))

cat("\n=== All drivers, 2000-2019 against 2000-2024 ===\n")
print(by_end %>% filter(end_year %in% c(2019, 2024)) %>%
        mutate(across(c(beta, se), ~ round(.x, 4)), p = round(p, 3)) %>%
        dplyr::select(end_year, term, beta, se, p))

# ---- (ii) static FE and LSDV on the two windows ------------
static <- lapply(c(2019, 2024), function(ymax) {
  d  <- build_panel(year_max = ymax, zero_rule = "multiplicative")
  pd <- pdata.frame(d, index = c("iso3c", "year"))
  rhs <- paste(X, collapse = " + ")
  fits <- list(
    "static FE, country and year effects" =
      plm(as.formula(paste("LE ~", rhs)), data = pd,
          model = "within", effect = "twoways"),
    "LSDV with lagged outcome" =
      plm(as.formula(paste("LE ~ lag(LE, 1) +", rhs)), data = pd,
          model = "within", effect = "twoways"))
  lapply(names(fits), function(nm) {
    m <- fits[[nm]]
    V <- plm::vcovHC(m, cluster = "group", method = "arellano")
    data.frame(end_year = ymax, model = nm, term = "IMM_DPT",
               beta = coef(m)["IMM_DPT"],
               se = sqrt(V["IMM_DPT", "IMM_DPT"]), row.names = NULL)
  }) %>% bind_rows()
}) %>% bind_rows() %>%
  mutate(p = 2 * pnorm(-abs(beta / se)))

cat("\n=== Immunisation in the static FE and LSDV, by window ===\n")
print(static %>% mutate(across(c(beta, se), ~ round(.x, 4)),
                        p = round(p, 3)))

# ---- (iii) changes in coverage and life expectancy ---------
d_all <- build_panel(year_max = 2024, zero_rule = "multiplicative")

change_pair <- function(y0, y1) {
  a <- d_all %>% filter(year == y0) %>%
    dplyr::select(iso3c, LE0 = LE, IMM0 = IMM_DPT)
  b <- d_all %>% filter(year == y1) %>%
    dplyr::select(iso3c, LE1 = LE, IMM1 = IMM_DPT)
  inner_join(a, b, by = "iso3c") %>%
    mutate(dLE = LE1 - LE0, dIMM = IMM1 - IMM0)
}

pairs <- list(`2019-2021` = c(2019, 2021), `2017-2019` = c(2017, 2019))
chg <- lapply(names(pairs), function(nm) {
  cp <- change_pair(pairs[[nm]][1], pairs[[nm]][2])
  ct <- cor.test(cp$dIMM, cp$dLE)
  sl <- lm(dLE ~ dIMM, data = cp)
  data.frame(period = nm, n_countries = nrow(cp),
             mean_dIMM = mean(cp$dIMM), mean_dLE = mean(cp$dLE),
             share_IMM_fell = mean(cp$dIMM < 0),
             cor = unname(ct$estimate), cor_lo = ct$conf.int[1],
             cor_hi = ct$conf.int[2], cor_p = ct$p.value,
             slope = unname(coef(sl)["dIMM"]),
             slope_se = sqrt(vcov(sl)["dIMM", "dIMM"]),
             row.names = NULL)
}) %>% bind_rows()

cat("\n=== Changes in DPT coverage and life expectancy across countries ===\n")
print(chg %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

write.csv(by_end, file.path(OUT, "40_imm_endyear.csv"), row.names = FALSE)
write.csv(static, file.path(OUT, "40_imm_static.csv"), row.names = FALSE)
write.csv(chg,    file.path(OUT, "40_imm_pandemic_changes.csv"),
          row.names = FALSE)
cat("\nwrote output/40_imm_endyear.csv, 40_imm_static.csv,",
    "40_imm_pandemic_changes.csv\n")
