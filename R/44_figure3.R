# 44: Figure 3, what the estimates imply for a planned shift of ten
#     percentage points in the public share
#
#   panel a  change in life expectancy within the year, 90% confidence
#            interval, ten times the interval of the impact coefficient;
#            the grey band marks +/- 0.125 years, ten times the
#            equivalence margin of +/- 0.0125
#   panel b  long-run change, ten times the 90% Fieller set for the
#            multiplier beta/(1 - alpha), drawn within +/- 3 years; an
#            arrowhead marks an end beyond the panel or at infinity, and
#            nothing is drawn where the estimated persistence is above
#            one and the multiplier is not defined
# Every number is read from output/39_planning.csv; no model is fitted.
#
# Reads  output/39_planning.csv
# Writes figures/Figure3.pdf, Figure3.png

source("00_common.R")
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork)
})

theme_pub <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = 0.3, colour = "grey92"),
          axis.line.x = element_line(linewidth = 0.4, colour = "black"),
          legend.position = "none")
}
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"   # as in script 28

# Segments for a Fieller set inside [-L, L], as in script 28
ARROW <- arrow(length = unit(0.07, "inches"), type = "closed")
fieller_segments <- function(y, lo, hi, type, L) {
  half <- function(y, a, b, open_a, open_b) {
    m <- (a + b) / 2
    rbind(data.frame(y = y, x = m, xend = a, arrow = open_a),
          data.frame(y = y, x = m, xend = b, arrow = open_b))
  }
  bind_rows(lapply(seq_along(y), function(i) switch(type[i],
    "bounded"    = half(y[i], max(lo[i], -L), min(hi[i], L),
                        lo[i] < -L, hi[i] > L),
    "whole line" = half(y[i], -L, L, TRUE, TRUE),
    NULL)))
}

tab <- read.csv(file.path(OUT, "39_planning.csv"), stringsAsFactors = FALSE)
stopifnot(!any(tab$fieller90_type == "exclusive/unbounded"))

LABELS <- c(
  "Reference specification" = "Reference specification",
  "+ expenditure per head, endogenous" = "+ CHE per head, endogenous",
  "+ expenditure per head, predetermined" = "+ CHE per head, predetermined",
  "Drivers predetermined" = "Drivers predetermined",
  "Drivers endogenous" = "Drivers endogenous",
  "Bias-corrected LSDV" = "Bias-corrected LSDV",
  "Low, lower-middle income in 2000" = "Low and lower-middle income",
  "Upper-middle, high income in 2000" = "Upper-middle and high income")
lab <- ifelse(tab$spec %in% names(LABELS), LABELS[tab$spec], tab$spec)
lab <- sub("With HIV prevalence, (\\d+) obs\\.", "+ HIV prevalence (n = \\1)", lab)
lab <- sub("Complete death registration, (\\d+) obs\\.",
           "Complete death registration (n = \\1)", lab)
tab$label <- lab
tab$ypos  <- nrow(tab):1
tab$kind  <- ifelse(tab$spec == "Reference specification", "ref", "var")
tab$lr_point <- ifelse(!is.na(tab$alpha) & tab$alpha < 1 &
                         tab$fieller90_type == "bounded",
                       10 * tab$beta / (1 - tab$alpha), NA_real_)

YS <- scale_y_continuous(breaks = tab$ypos, labels = tab$label,
                         limits = c(0.5, nrow(tab) + 0.5))
pts <- function(p) p +
  scale_shape_manual(values = c(ref = 22, var = 21)) +
  scale_fill_manual(values = c(ref = ORANGE, var = BLUE)) +
  scale_colour_manual(values = c(ref = ORANGE, var = BLUE))

pa <- pts(ggplot(tab, aes(y = ypos)) +
  annotate("rect", xmin = -0.125, xmax = 0.125, ymin = -Inf, ymax = Inf,
           fill = "grey88") +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "black") +
  geom_errorbarh(aes(xmin = shift_lo, xmax = shift_hi, colour = kind),
                 height = 0, linewidth = 0.6) +
  geom_point(aes(x = 10 * beta, shape = kind, fill = kind), size = 2.6,
             colour = "black")) +
  YS + labs(x = "Change within the year (years of life expectancy)",
            y = NULL) +
  coord_cartesian(xlim = c(-0.6, 0.6)) +
  theme_pub(10) + theme(plot.margin = margin(12, 10, 6, 6))

CAP <- 3
fs <- fieller_segments(tab$ypos, tab$lr_lo, tab$lr_hi,
                       tab$fieller90_type, CAP)
fs$kind <- tab$kind[match(fs$y, tab$ypos)]
pb <- pts(ggplot() +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "black") +
  geom_segment(data = fs %>% filter(!arrow),
               aes(x = x, xend = xend, y = y, yend = y, colour = kind),
               linewidth = 0.6) +
  geom_segment(data = fs %>% filter(arrow),
               aes(x = x, xend = xend, y = y, yend = y, colour = kind),
               linewidth = 0.6, arrow = ARROW) +
  geom_point(data = tab %>% filter(!is.na(lr_point)),
             aes(x = lr_point, y = ypos, shape = kind, fill = kind),
             size = 2.6, colour = "black")) +
  YS + labs(x = "Change in the long run (years of life expectancy)",
            y = NULL) +
  coord_cartesian(xlim = c(-CAP, CAP)) +
  theme_pub(10) + theme(axis.text.y = element_blank(),
                        plot.margin = margin(12, 10, 6, 0))

F3 <- (pa | pb) + plot_layout(widths = c(1.35, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 12))
save_fig("Figure3", F3, 10.2, 4.6)

cat("\n=== Figure 3 rows ===\n")
print(tab %>% mutate(across(c(beta, shift_lo, shift_hi, lr_lo, lr_hi,
                              lr_point), ~ round(.x, 2))) %>%
        dplyr::select(label, beta, shift_lo, shift_hi, fieller90_type,
                      lr_lo, lr_hi, lr_point))
