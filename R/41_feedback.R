# 41: how much feedback from mortality to the public share would
#     overturn the short-run bound?
#
# The reference System GMM treats the drivers as strictly exogenous:
# the public share does not respond to shocks to life expectancy at
# any time. Three pieces of evidence on that assumption, on 2000-2024
# and on 2000-2019:
#   (i)   the test of strict exogeneity of Wooldridge (2010, Section
#         10.7.1): the leads x_{i,t+1} of the drivers are added to the
#         within model; under strict exogeneity their coefficients are
#         zero. Static two-way FE and LSDV with the lagged outcome,
#         country-clustered Wald tests;
#   (ii)  a feedback regression of the public share on its own lag and
#         on last year's life expectancy, with country and year
#         effects;
#   (iii) a sensitivity analysis. If the public share responds to the
#         life-expectancy shock of the same year, with correlation rho
#         between the residual public share and the shock, the
#         least-squares bias of the coefficient is
#             b(rho) = rho * sigma_eps / sd(PUB~),
#         where sigma_eps is the standard deviation of the shock and
#         PUB~ the public share net of the other regressors, of the
#         lagged outcome and of country and year effects (Frisch-Waugh-
#         Lovell). The shock is taken from the reference System GMM:
#         eps = LE - alpha*LE_{t-1} - x'beta, net of country and year
#         effects. The script reports how the 90% interval of the
#         reference estimate, shifted by b(rho), moves with rho; the
#         correlation at which a ten-point shift could change life
#         expectancy within the year by a quarter or half a year; and,
#         as a benchmark, the observed correlation between the residual
#         public share and last year's shock, with a country-cluster
#         bootstrap interval. The formula is the least-squares one, so
#         applied to the GMM estimate it is an approximation.
#
# Reads  data/ through build_panel()
# Writes output/41_lead_tests.csv, 41_feedback_regression.csv,
#        41_sensitivity.csv

source("00_common.R")
suppressPackageStartupMessages(library(plm))
set.seed(20261216)

X   <- c("log_GNI", "EDU_GROSS", "PUB", "OOP_share", "IMM_DPT", "SANITATION")
rhs <- paste(X, collapse = " + ")
lds <- paste0("lead(", X, ", 1)", collapse = " + ")
fg  <- LE ~ lag(LE, 1) + log_GNI + EDU_GROSS + PUB + OOP_share +
            IMM_DPT + SANITATION | lag(LE, 2:5)

wald_leads <- function(m) {
  V  <- plm::vcovHC(m, cluster = "group", method = "arellano")
  ln <- grep("^lead", names(coef(m)), value = TRUE)
  b  <- coef(m)[ln]
  W  <- as.numeric(t(b) %*% solve(V[ln, ln]) %*% b)
  list(joint_W = W, joint_df = length(ln),
       joint_p = pchisq(W, length(ln), lower.tail = FALSE),
       pub_b = b["lead(PUB, 1)"],
       pub_se = sqrt(V["lead(PUB, 1)", "lead(PUB, 1)"]),
       nobs = nobs(m),
       each = data.frame(term = ln, beta = b, se = sqrt(diag(V)[ln]),
                         row.names = NULL))
}

run_window <- function(ymax) {
  d  <- build_panel(year_max = ymax, zero_rule = "multiplicative")
  pd <- pdata.frame(d, index = c("iso3c", "year"))
  win <- sprintf("2000-%d", ymax)

  # ---- (i) lead tests ----------------------------------------
  m_s <- plm(as.formula(paste("LE ~", rhs, "+", lds)), data = pd,
             model = "within", effect = "twoways")
  m_d <- plm(as.formula(paste("LE ~ lag(LE, 1) +", rhs, "+", lds)),
             data = pd, model = "within", effect = "twoways")
  lt <- lapply(list(`static FE, country and year effects` = m_s,
                    `LSDV with lagged outcome` = m_d), wald_leads)
  leads <- bind_rows(lapply(names(lt), function(nm) {
    w <- lt[[nm]]
    data.frame(window = win, model = nm, n_obs = w$nobs,
               lead_PUB = w$pub_b, lead_PUB_se = w$pub_se,
               lead_PUB_p = 2 * pnorm(-abs(w$pub_b / w$pub_se)),
               joint_W = w$joint_W, joint_df = w$joint_df,
               joint_p = w$joint_p, row.names = NULL)
  }))
  each <- bind_rows(lapply(names(lt), function(nm)
    lt[[nm]]$each %>% mutate(window = win, model = nm,
                             p = 2 * pnorm(-abs(beta / se)))))

  # ---- (ii) feedback regression ------------------------------
  m_f <- plm(PUB ~ lag(PUB, 1) + lag(LE, 1) + lag(log_GNI, 1) +
               lag(OOP_share, 1), data = pd,
             model = "within", effect = "twoways")
  Vf <- plm::vcovHC(m_f, cluster = "group", method = "arellano")
  fb <- data.frame(window = win, n_obs = nobs(m_f),
                   term = names(coef(m_f)), beta = coef(m_f),
                   se = sqrt(diag(Vf)), row.names = NULL) %>%
    mutate(p = 2 * pnorm(-abs(beta / se)),
           lo = beta - 1.96 * se, hi = beta + 1.96 * se)

  # ---- (iii) sensitivity -------------------------------------
  g <- pgmm(fg, data = pd, effect = "twoways", model = "twosteps",
            transformation = "ld", collapse = TRUE)
  bg <- coef(g); Vg <- pgmm_vcov(g)
  b_pub <- unname(bg["PUB"]); se_pub <- sqrt(Vg["PUB", "PUB"])
  lo90 <- b_pub - qnorm(0.95) * se_pub
  hi90 <- b_pub + qnorm(0.95) * se_pub

  # the shock implied by the GMM coefficients, net of country and
  # year effects
  dd <- d %>% arrange(iso3c, year) %>% group_by(iso3c) %>%
    mutate(LE_l1 = ifelse(dplyr::lag(year) == year - 1,
                          dplyr::lag(LE), NA_real_)) %>%
    ungroup() %>% filter(!is.na(LE_l1))
  xb <- as.matrix(dd[, X]) %*% bg[X]
  dd$u <- as.numeric(dd$LE - bg["lag(LE, 1)"] * dd$LE_l1 - xb)
  dd$eps <- residuals(lm(u ~ factor(iso3c) + factor(year), data = dd))

  # the public share net of the other regressors, the lagged outcome
  # and country and year effects
  fx <- as.formula(paste("PUB ~ LE_l1 +",
                         paste(setdiff(X, "PUB"), collapse = " + "),
                         "+ factor(iso3c) + factor(year)"))
  dd$pub_t <- residuals(lm(fx, data = dd))

  sig_eps <- sd(dd$eps)
  sd_pub  <- sd(dd$pub_t)
  k <- sig_eps / sd_pub            # bias per unit of correlation

  # observed correlation with last year's shock, cluster bootstrap
  lagged <- dd %>% dplyr::select(iso3c, year, pub_t) %>%
    inner_join(dd %>% transmute(iso3c, year = year + 1, eps_l1 = eps),
               by = c("iso3c", "year"))
  r_l1 <- cor(lagged$pub_t, lagged$eps_l1)
  ids <- unique(lagged$iso3c)
  sp  <- split(lagged, lagged$iso3c)
  boot <- replicate(999, {
    s <- bind_rows(sp[sample(ids, replace = TRUE)])
    cor(s$pub_t, s$eps_l1)
  })
  r_ci <- unname(quantile(boot, c(0.025, 0.975)))

  # correlation at which the shifted 90% interval reaches +/- U years
  # per percentage point; true beta = estimate - b(rho)
  rho_for <- function(U) c(up = (hi90 - U) / k, down = (lo90 + U) / k)
  shifted <- function(rho) 10 * c(lo90 - rho * k, hi90 - rho * k)
  r_max <- max(abs(r_ci))

  sens <- data.frame(
    window = win, n_obs_gmm = nrow(d), n_obs_shock = nrow(dd),
    beta = b_pub, se = se_pub, lo90 = lo90, hi90 = hi90,
    sigma_eps = sig_eps, sd_pub_resid = sd_pub, bias_per_rho = k,
    rho_lag1 = r_l1, rho_lag1_lo = r_ci[1], rho_lag1_hi = r_ci[2],
    ten_lo = 10 * lo90, ten_hi = 10 * hi90,
    ten_lo_at_maxlag = min(shifted(r_max)[1], shifted(-r_max)[1]),
    ten_hi_at_maxlag = max(shifted(r_max)[2], shifted(-r_max)[2]),
    rho_quarter_up = rho_for(0.025)["up"],
    rho_quarter_down = rho_for(0.025)["down"],
    rho_half_up = rho_for(0.05)["up"],
    rho_half_down = rho_for(0.05)["down"],
    row.names = NULL)

  list(leads = leads, each = each, fb = fb, sens = sens)
}

res <- lapply(c(2024, 2019), run_window)

leads <- bind_rows(lapply(res, `[[`, "leads"))
each  <- bind_rows(lapply(res, `[[`, "each"))
fb    <- bind_rows(lapply(res, `[[`, "fb"))
sens  <- bind_rows(lapply(res, `[[`, "sens"))

cat("=== (i) Wooldridge test of strict exogeneity ===\n")
print(leads %>% mutate(across(where(is.numeric), ~ round(.x, 4))))
cat("\nLead coefficients, all drivers:\n")
print(each %>% mutate(across(c(beta, se, p), ~ round(.x, 4))))

cat("\n=== (ii) Feedback: public share on last year's life expectancy ===\n")
print(fb %>% mutate(across(c(beta, se, p, lo, hi), ~ round(.x, 4))))

cat("\n=== (iii) Sensitivity of the short-run bound to feedback ===\n")
print(t(sens %>% mutate(across(where(is.numeric), ~ round(.x, 4)))))

write.csv(bind_rows(leads), file.path(OUT, "41_lead_tests.csv"),
          row.names = FALSE)
write.csv(fb,   file.path(OUT, "41_feedback_regression.csv"),
          row.names = FALSE)
write.csv(sens, file.path(OUT, "41_sensitivity.csv"), row.names = FALSE)
cat("\nwrote output/41_lead_tests.csv, 41_feedback_regression.csv,",
    "41_sensitivity.csv\n")
