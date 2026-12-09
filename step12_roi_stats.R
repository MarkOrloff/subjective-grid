# Step 12: ROI statistics computed in R, and Figs 3B-D, 4E and 5A-D.
#
# What it does: from each participant's ROI estimates, tests the subjective against the objective grid-like code
# and the region x map-type interaction, tests the grid-like code at the 4- to 8-fold control symmetries, correlates
# the grid-like and positional codes with the distance behavioral effect (with Williams' tests of left vs right EC),
# and correlates the grid-like code with the value-difference code, also controlling for inverse temperature.
# Grid-like and value-difference codes are whole-ROI means; positional codes (RSA) are the mean of each participant's
# own top 33% of voxels. Files are matched by subject ID.
#
# Inputs:  results/group/<analysis>/<roi>.mat (ROIall, voxels x subjects; subIDs; the grid_subjective files also need
#          tP05, the voxels with P < 0.05 in the group t-map), results/models/parameters.csv,
#          results/behavior/distance_effect.csv
# Outputs: results/stats/step12_roi_stats.csv (one row per number, with the figure or section it belongs to) and
#          the panels results/figures/fig3B_*.png, fig3C_*.png, fig3D_*.png, fig4E_*.png, fig5*.png
# Paper:   Figs. 3B-D, 4E and 5A-D, and the grid, positional-code and brain-behaviour statistics in Results.
# Run from the repository root: Rscript step12_roi_stats.R
# R packages: R.matlab, ggplot2, car, psych, ppcor.

library(R.matlab)
library(ggplot2)

dir.create("results/stats", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

objective_color <- "#F1A17E"
subjective_color <- "#08D99A"

# One estimate per subject: the mean over the ROI's voxels, or over each subject's own top fraction of voxels
# (floor(fraction x number of voxels), ranked separately for every subject and map, missing voxels last and ignored).
roi_values <- function(analysis, roi, top = 1) {
  m <- readMat(file.path("results/group", analysis, paste0(roi, ".mat")))
  n_keep <- floor(nrow(m$ROIall) * top)
  value <- apply(m$ROIall, 2, function(v) mean(sort(v, decreasing = TRUE, na.last = TRUE)[seq_len(n_keep)],
                                               na.rm = TRUE))
  data.frame(subject = sub("^sub-", "", unlist(m$subIDs)), value = value)
}

# Rows of the statistics table, one per number.
# The dotted argument names stop R from partially matching a statistic called t or r to test or roi.
stat_rows <- function(.paper, .test, .roi, ...) {
  values <- sapply(list(...), as.numeric)
  data.frame(paper = .paper, test = .test, roi = .roi, quantity = names(values), value = unname(values))
}

distance <- read.csv("results/behavior/distance_effect.csv")
distance$subject <- sub("^sub-", "", distance$subject)
parameters <- read.csv("results/models/parameters.csv")
parameters$subject <- sub("^sub-", "", parameters$subject)

stats <- NULL
grid_rois <- c(funcEC_R = "right EC", funcmPFC = "mPFC")

# ---- Fig 3B: subjective vs objective grid-like code ----
# Paired t-test, one-sided for subjective > objective; Cohen's d_z (mean / SD of the differences).
for (roi in names(grid_rois)) {
  grid <- merge(setNames(roi_values("grid_objective", roi), c("subject", "objective")),
                setNames(roi_values("grid_subjective", roi), c("subject", "subjective")), by = "subject")
  difference <- grid$subjective - grid$objective
  tt <- t.test(grid$subjective, grid$objective, paired = TRUE, alternative = "greater")
  stats <- rbind(stats, stat_rows("Fig. 3B", "grid-like code, subjective > objective (paired t, one-sided)", roi,
                                  n = nrow(grid), t = tt$statistic, df = tt$parameter, p = tt$p.value,
                                  d = mean(difference) / sd(difference)))

  y_max <- max(abs(c(grid$objective, grid$subjective)))
  p <- ggplot(grid) +
    geom_segment(aes(x = 1, xend = 1.5, y = objective, yend = subjective), color = "#808080", linewidth = 1) +
    geom_point(aes(x = 1, y = objective), fill = objective_color, size = 5, shape = 21, color = "black") +
    geom_point(aes(x = 1.5, y = subjective), fill = subjective_color, size = 5, shape = 21, color = "black") +
    geom_violin(aes(x = 0.7, y = objective, group = 1), fill = objective_color, color = "black", linewidth = 1,
                scale = "width", trim = TRUE, width = 0.3) +
    geom_violin(aes(x = 1.8, y = subjective, group = 1), fill = subjective_color, color = "black", linewidth = 1,
                scale = "width", trim = TRUE, width = 0.3) +
    annotate("segment", x = 0.6, xend = 0.8, y = mean(grid$objective), yend = mean(grid$objective), linewidth = 1.5) +
    annotate("segment", x = 1.7, xend = 1.9, y = mean(grid$subjective), yend = mean(grid$subjective), linewidth = 1.5) +
    geom_hline(yintercept = 0, color = "black") +
    scale_x_continuous(breaks = c(1, 1.5), labels = c("objective", "subjective"), limits = c(0.4, 2.1)) +
    coord_cartesian(ylim = c(-y_max, y_max)) +
    labs(x = NULL, y = "grid-like representation (β)", title = grid_rois[[roi]]) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 24, angle = 45, hjust = 1), axis.text.y = element_text(size = 24),
          axis.title = element_text(size = 24), panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 24), plot.margin = unit(c(1, 1, 1, 1), "cm"))
  ggsave(file.path("results/figures", paste0("fig3B_", roi, ".png")), p, width = 5, height = 8, dpi = 600)
}

# ---- Region (right EC, mPFC) x map type (objective, subjective) ANOVA ----
# Repeated-measures ANOVA on the whole-ROI means, Type III univariate tests (car::Anova on a multivariate lm).
cells <- Reduce(function(a, b) merge(a, b, by = "subject"), list(
  setNames(roi_values("grid_objective", "funcEC_R"), c("subject", "EC_objective")),
  setNames(roi_values("grid_subjective", "funcEC_R"), c("subject", "EC_subjective")),
  setNames(roi_values("grid_objective", "funcmPFC"), c("subject", "mPFC_objective")),
  setNames(roi_values("grid_subjective", "funcmPFC"), c("subject", "mPFC_subjective"))))
design <- expand.grid(Type = factor(c("objective", "subjective")), ROI = factor(c("EC", "mPFC")))
Y <- as.matrix(cells[, paste(design$ROI, design$Type, sep = "_")])
anova_fit <- car::Anova(lm(Y ~ 1), idata = design, idesign = ~ ROI * Type, type = "III")
region_by_map <- as.matrix(unclass(summary(anova_fit, multivariate = FALSE)$univariate.tests))["ROI:Type", ]
stats <- rbind(stats, stat_rows("Results", "region x map type interaction (repeated-measures ANOVA)", "funcEC_R, funcmPFC",
                                n = nrow(Y), F = region_by_map[["F value"]], df1 = region_by_map[["num Df"]],
                                df2 = region_by_map[["den Df"]], p = region_by_map[["Pr(>F)"]]))

# ---- Fig 3C: 4- to 8-fold control symmetries ----
# Subjective grid-like code averaged over the voxels with P < 0.05 (one-sided, uncorrected) in the 6-fold subjective
# group map, leaving out exact zeros; one-sample t-test, one-sided for > 0.
fold_analyses <- c("4" = "grid_subjective_fold4", "5" = "grid_subjective_fold5", "6" = "grid_subjective",
                   "7" = "grid_subjective_fold7", "8" = "grid_subjective_fold8")
for (roi in names(grid_rois)) {
  six_fold <- readMat(file.path("results/group/grid_subjective", paste0(roi, ".mat")))
  voxels <- as.vector(six_fold$tP05) > 0
  stats <- rbind(stats, stat_rows("Methods", "voxels with P < 0.05 in the 6-fold subjective group map", roi,
                                  n_voxels = sum(voxels)))
  bars <- NULL
  points <- NULL
  for (k in names(fold_analyses)) {
    roi_all <- readMat(file.path("results/group", fold_analyses[[k]], paste0(roi, ".mat")))$ROIall
    x <- apply(roi_all[voxels, , drop = FALSE], 2, function(v) mean(v[v != 0], na.rm = TRUE))
    tt <- t.test(x, alternative = "greater")
    stats <- rbind(stats, stat_rows("Fig. 3C", paste0(k, "-fold subjective grid-like code > 0 (one-sample t, one-sided)"),
                                    roi, n = length(x), t = tt$statistic, df = tt$parameter, p = tt$p.value,
                                    d = mean(x) / sd(x)))
    # Periodicities with P > 0.05 are drawn faded.
    alpha <- ifelse(tt$p.value > 0.05, 0.4, 1)
    bars <- rbind(bars, data.frame(periodicity = k, mean = mean(x), se = sd(x) / sqrt(length(x)), alpha = alpha))
    points <- rbind(points, data.frame(periodicity = k, value = x, alpha = alpha))
  }

  y_max <- max(abs(points$value))
  p <- ggplot() +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    geom_col(data = bars, aes(x = periodicity, y = mean, alpha = alpha), fill = subjective_color, color = "black",
             linewidth = 1) +
    geom_errorbar(data = bars, aes(x = periodicity, ymin = mean - se, ymax = mean + se, alpha = alpha), width = 0,
                  color = "black", linewidth = 1) +
    geom_point(data = points, aes(x = periodicity, y = value, alpha = alpha),
               position = position_jitter(width = 0.15), size = 2.25, shape = 16, color = "gray") +
    scale_alpha_identity() +
    coord_cartesian(ylim = c(-y_max, y_max)) +
    labs(x = "periodicity", y = "subjective grid-like\nrepresentation (β)", title = grid_rois[[roi]]) +
    theme_minimal() +
    theme(axis.text = element_text(size = 24), axis.title = element_text(size = 32), panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 24))
  ggsave(file.path("results/figures", paste0("fig3C_", roi, ".png")), p, width = 5, height = 8, dpi = 600)
}

# ---- Figs 3D and 4E: map strength vs the distance behavioral effect ----
# Pearson r, one-sided for r > 0. Grid-like code: whole-ROI mean; positional code: each subject's top 33% of voxels.
maps <- data.frame(
  column = c("grid_right_EC", "grid_mPFC", "grid_left_EC", "rsa_left_EC", "rsa_right_EC", "rsa_mPFC"),
  analysis = rep(c("grid_subjective", "rsa_subjective"), each = 3),
  roi = c("funcEC_R", "funcmPFC", "funcEC_L", "anatEC_L", "anatEC_R", "anatmPFC"),
  top = rep(c(1, 0.33), each = 3),
  paper = c("Fig. 3D", "Fig. 3D", "Results", "Fig. 4E", "Fig. 4E", "Fig. 4E"),
  measure = rep(c("grid-like code (whole ROI)", "positional code (top 33% of voxels)"), each = 3),
  region = c("right EC", "mPFC", "left EC", "left EC", "right EC", "mPFC"),
  ylabel = rep(c("subjective grid-like\nrepresentation (β)", "subjective positional\ncode representation"), each = 3),
  figure = c("fig3D_right_EC", "fig3D_mPFC", NA, "fig4E_left_EC", "fig4E_right_EC", "fig4E_mPFC"),
  r = NA_real_,
  p = NA_real_)
brain_behavior <- distance[, c("subject", "beta")]
for (i in seq_len(nrow(maps))) {
  brain_behavior <- merge(brain_behavior, setNames(roi_values(maps$analysis[i], maps$roi[i], maps$top[i]),
                                                   c("subject", maps$column[i])), by = "subject")
}
for (i in seq_len(nrow(maps))) {
  ct <- cor.test(brain_behavior$beta, brain_behavior[[maps$column[i]]], alternative = "greater")
  maps$r[i] <- unname(ct$estimate)
  maps$p[i] <- ct$p.value
  stats <- rbind(stats, stat_rows(maps$paper[i], paste(maps$measure[i], "vs distance effect (Pearson r, one-sided)"),
                                  maps$roi[i], n = nrow(brain_behavior), r = maps$r[i], p = maps$p[i]))
}
x_max <- max(abs(brain_behavior$beta))
for (i in which(!is.na(maps$figure))) {
  panel <- data.frame(beta = brain_behavior$beta, value = brain_behavior[[maps$column[i]]])
  y_max <- max(abs(panel$value))
  p <- ggplot(panel, aes(x = beta, y = value)) +
    geom_vline(xintercept = 0, color = "black") +
    geom_hline(yintercept = 0, color = "black") +
    geom_point(size = 9, color = "black", fill = subjective_color, shape = 21, stroke = 1.5) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "black", linewidth = 2) +
    scale_x_continuous(limits = c(-x_max, x_max)) +
    scale_y_continuous(limits = c(-y_max, y_max), labels = function(v) sprintf("%.2f", v)) +
    labs(x = "distance behavioral effect (β)", y = maps$ylabel[i],
         title = sprintf("%s: r = %.2f, P = %s", maps$region[i], maps$r[i], signif(maps$p[i], 2))) +
    theme_minimal() +
    theme(panel.grid = element_blank(), axis.text = element_text(size = 24), axis.title = element_text(size = 24),
          plot.title = element_text(size = 24, hjust = 0.5), aspect.ratio = 1)
  ggsave(file.path("results/figures", paste0(maps$figure[i], ".png")), p, width = 8, height = 8, dpi = 600)
}

# ---- Left vs right EC ----
# Williams' test for two dependent correlations that share the distance effect (psych::r.test; t on n - 3 df,
# two-sided).
williams <- function(left, right) {
  psych::r.test(n = nrow(brain_behavior), r12 = cor(brain_behavior$beta, left), r13 = cor(brain_behavior$beta, right),
                r23 = cor(left, right))
}
w <- williams(brain_behavior$grid_left_EC, brain_behavior$grid_right_EC)
stats <- rbind(stats, stat_rows("Results", "left vs right EC grid-like code vs distance effect (Williams, two-sided)",
                                "funcEC_L vs funcEC_R", t = w$t, df = nrow(brain_behavior) - 3, p = w$p))
w <- williams(brain_behavior$rsa_left_EC, brain_behavior$rsa_right_EC)
stats <- rbind(stats, stat_rows("Results", "left vs right EC positional code vs distance effect (Williams, two-sided)",
                                "anatEC_L vs anatEC_R", t = w$t, df = nrow(brain_behavior) - 3, p = w$p))

# ---- Fig 5: grid-like code vs value-difference code ----
# Pearson r, one-sided for r > 0, and partial r controlling for the inverse temperature (beta) of the
# prospect-theory model.
value_rois <- c(PCC_ventral = "vPCC", PCC_dorsal = "dPCC", vmPFC_caudal = "caudal vmPFC",
                vmPFC_rostral = "rostral vmPFC")
grid_value <- function(grid_roi, value_roi) {
  d <- Reduce(function(a, b) merge(a, b, by = "subject"), list(
    setNames(roi_values("grid_subjective", grid_roi), c("subject", "grid")),
    setNames(roi_values("value_subjective", value_roi), c("subject", "value")),
    parameters[, c("subject", "beta")]))
  # Value-ROI estimates are rounded to 2 decimals before correlating.
  d$value <- round(d$value, 2)
  d
}
for (grid_roi in names(grid_rois)) {
  for (value_roi in names(value_rois)) {
    d <- grid_value(grid_roi, value_roi)
    ct <- cor.test(d$grid, d$value, alternative = "greater")
    pc <- ppcor::pcor.test(d$grid, d$value, d$beta)
    # pcor.test's P is two-sided; halved in the direction of r for the one-sided test.
    partial_p <- ifelse(pc$estimate > 0, pc$p.value / 2, 1 - pc$p.value / 2)
    stats <- rbind(stats, stat_rows(c(funcEC_R = "Fig. 5", funcmPFC = "Results")[[grid_roi]],
                                    "grid-like vs value-difference code (r; partial r given inverse temperature)",
                                    paste(grid_roi, "vs", value_roi), n = nrow(d), r = ct$estimate, p = ct$p.value,
                                    partial_r = pc$estimate, partial_p = partial_p))
  }
}
fig5_panels <- c(PCC_ventral = "A", PCC_dorsal = "B", vmPFC_caudal = "C", vmPFC_rostral = "D")
for (value_roi in names(value_rois)) {
  d <- grid_value("funcEC_R", value_roi)
  ct <- cor.test(d$grid, d$value, alternative = "greater")
  x_max <- max(abs(d$grid))
  y_max <- max(abs(d$value))
  p <- ggplot(d, aes(x = grid, y = value)) +
    geom_point(size = 6.5, color = "black", fill = subjective_color, shape = 21) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "black", linewidth = 2) +
    geom_hline(yintercept = 0, color = "black") +
    geom_vline(xintercept = 0, color = "black") +
    scale_x_continuous(limits = c(-x_max, x_max), labels = function(v) sprintf("%.1f", v)) +
    scale_y_continuous(limits = c(-y_max, y_max), labels = function(v) sprintf("%.1f", v)) +
    labs(x = "grid-like representation in EC", y = paste(value_rois[[value_roi]], "value representation"),
         title = sprintf("r = %.2f, P = %s", ct$estimate, signif(ct$p.value, 2))) +
    theme_minimal() +
    theme(panel.grid = element_blank(), axis.text = element_text(size = 24), axis.title = element_text(size = 24),
          plot.title = element_text(size = 24, hjust = 0.5), aspect.ratio = 1)
  ggsave(file.path("results/figures", paste0("fig5", fig5_panels[[value_roi]], "_", value_roi, ".png")), p,
         width = 8, height = 8, dpi = 600)
}

write.csv(stats, "results/stats/step12_roi_stats.csv", row.names = FALSE)
