# step4_choice_models.R
# Fits two hierarchical Bayesian choice models (Stan) to every choice, compares them with the integrated
# BIC (iBIC), and draws the example subjective value space.
#   multRPpWeight  subjective model (cumulative prospect theory): U = w(P) * A^rho, Prelec w(P) with alpha
#   mult           objective model (expected value): U = P * A
#   In both models P(choose option 1) = logistic(beta * (U1 - U2)).
#   Both are fitted to the same 216 trials per participant.
# Run from the repository root: Rscript step4_choice_models.R
# Inputs:  subjects.txt; data/behavior/task1_run<r>_<id>_<timestamp>.mat; models/<model>.stan
# Outputs: results/models/parameters.csv        posterior medians per participant of the subjective model: rho,
#                                               alpha and beta
#          results/models/model_comparison.csv  iBIC of the objective and subjective models
#          results/models/convergence.csv       largest R-hat and smallest effective N of each model
#          results/models/<model>_fit.rds       the fitted models
#          results/figures/fig1c_model_comparison.png, fig2e_space_{objective,subjective}.png,
#          fig2e_vectors_{objective,subjective}.png
# Paper:   Fig. 1C (iBIC, Results), Fig. 2E, R-hat and effective N (Methods). parameters.csv defines each
#          participant's subjective space for all later steps, and its beta is the Fig. 5 covariate.
# Needs:   R with rstan (2.32.7 tested), loo, R.matlab, ggplot2 >= 3.4 and scales.

library(rstan)
library(R.matlab)
library(ggplot2)

options(mc.cores = parallel::detectCores())
dir.create("results/models", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

subjects <- readLines("subjects.txt")

# Every answered trial of one run, in order (unanswered trials are logged with an empty choice). Probability is
# logged in steps 1-10 (10-100%), amount in $1-10; choice is the option chosen (1 or 2).
read_run <- function(id, run) {
  file <- Sys.glob(sprintf("data/behavior/task1_run%d_%s_*.mat", run, id))
  stopifnot(length(file) == 1)
  trial_log <- readMat(file)$experimentLog
  answered <- lengths(trial_log["choice", 1, ]) > 0
  field <- function(name) as.numeric(unlist(trial_log[name, 1, answered]))
  data.frame(subject = id, run = run, practice = field("practiceTrial"),
             prob1 = field("Prob1"), mag1 = field("Mgnt1"), prob2 = field("Prob2"), mag2 = field("Mgnt2"),
             choice = field("choice"))
}
trials <- do.call(rbind, lapply(subjects, function(id) do.call(rbind, lapply(1:3, read_run, id = id))))

# The models see every choice, including run 1's 6 practice trials: 216 per participant (Methods).
trial_counts <- as.vector(table(factor(trials$subject, levels = subjects)))
stopifnot(all(trial_counts == 216))

stan_data <- list(numObservation = nrow(trials), numSubject = length(subjects), trialNum = trial_counts,
                  leftChoice = as.integer(2 - trials$choice), P1 = trials$prob1 / 10, M1 = trials$mag1,
                  P2 = trials$prob2 / 10, M2 = trials$mag2)

# ---- Model fits ----
fit_model <- function(model) {
  stan(file = file.path("models", paste0(model, ".stan")), data = stan_data, chains = 4, iter = 5000,
       warmup = 2000, init = 0, control = list(adapt_delta = 0.8, max_treedepth = 15, stepsize = 0.01),
       seed = 9)  # fixed seed; the paper's fits were not seeded
}
models <- c(subjective = "multRPpWeight", objective = "mult")
fits <- lapply(models, fit_model)
for (m in names(models)) saveRDS(fits[[m]], file.path("results/models", paste0(models[[m]], "_fit.rds")))

# Each participant's parameters are the posterior medians.
posterior_median <- function(fit, parameter) apply(rstan::extract(fit, pars = parameter)[[parameter]], 2, median)
parameters <- data.frame(subject = as.integer(subjects),
                         rho = posterior_median(fits$subjective, "rp"),
                         alpha = posterior_median(fits$subjective, "pw"),
                         beta = posterior_median(fits$subjective, "it"))
write.csv(parameters, "results/models/parameters.csv", row.names = FALSE)

# ---- Fig. 1C: model comparison ----
# iBIC = -2 * (sum over participants of log(posterior mean of the likelihood) - k / 2 * log(all trials, 35 x 216)).
# A hierarchical model has a group mean and SD per parameter: k = 2 (objective) and 6 (subjective).
ibic <- function(fit, k) {
  likelihood <- exp(loo::extract_log_lik(fit))
  -2 * (sum(log(colMeans(likelihood))) - k / 2 * log(nrow(trials)))
}
comparison <- data.frame(model = c("objective", "subjective"),
                         iBIC = c(ibic(fits$objective, 2), ibic(fits$subjective, 6)))
write.csv(comparison, "results/models/model_comparison.csv", row.names = FALSE)
print(comparison)

fig1c <- ggplot(comparison, aes(x = model, y = iBIC, fill = model)) +
  geom_col(color = "black", linewidth = 1.5) +
  geom_text(aes(label = round(iBIC)), position = position_stack(vjust = 0.95), size = 8) +
  scale_fill_manual(values = c(objective = "#F1A17E", subjective = "#08D99A")) +
  scale_y_continuous(breaks = c(0, 5000)) +
  labs(x = "", y = "iBIC") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 24, color = "black"),
        axis.text.y = element_text(size = 24, color = "black"),
        axis.title = element_text(size = 24, color = "black"),
        panel.grid = element_blank(), plot.margin = unit(c(1, 1, 1, 1), "cm"), legend.position = "none")
ggsave("results/figures/fig1c_model_comparison.png", fig1c, width = 5, height = 8, dpi = 600)

# ---- Convergence (Methods: R-hat < 1.1, effective N > 2600) ----
# Over every model parameter: group means and SDs, raw and transformed participant parameters.
convergence <- do.call(rbind, lapply(names(models), function(m) {
  pars <- setdiff(fits[[m]]@model_pars, c("log_lik", "trialCount", "lp__"))
  s <- summary(fits[[m]], pars = pars)$summary
  data.frame(model = models[[m]], max_Rhat = max(s[, "Rhat"]), min_n_eff = min(s[, "n_eff"]))
}))
write.csv(convergence, "results/models/convergence.csv", row.names = FALSE)
print(convergence)

# ---- Fig. 2E: shape space and decision vectors of subject 5 (sub-164), objective and subjective ----
prelec <- function(p, alpha) exp(-(-log(p))^alpha)
example <- parameters[parameters$subject == 164, ]
colors <- c(objective = "#F1A17E", subjective = "#08D99A")

# The 88 shapes of a set: the 10 x 10 grid without 6 shapes in each of the low-low and high-high corners.
shapes <- subset(expand.grid(prob = 1:10, mag = 1:10),
                 !((mag == 1 & prob <= 3) | (mag == 2 & prob <= 2) | (mag == 3 & prob == 1) |
                     (mag == 10 & prob >= 8) | (mag == 9 & prob >= 9) | (mag == 8 & prob == 10)))
# The subject's subjective axes: weighted probability and transformed amount of steps 1-10, scaled to [0, 1].
prob_subjective <- scales::rescale(prelec((1:10) / 10, example$alpha))
mag_subjective <- scales::rescale((1:10)^example$rho)
# The four example decision vectors of Fig. 2D: (probability step, amount) of option 1 -> option 2.
example_vectors <- data.frame(prob1 = c(1, 3, 4, 8), mag1 = c(5, 6, 5, 3), prob2 = c(2, 1, 7, 3), mag2 = c(10, 4, 2, 10))

space_plot <- function(points, arrows, color) {
  ggplot(points, aes(x, y)) +
    geom_point(size = 5.5, shape = 21, color = "black", fill = color, stroke = 1) +
    geom_segment(data = arrows, aes(x = x1, y = y1, xend = x2, yend = y2), linewidth = 1,
                 arrow = arrow(length = unit(0.2, "cm"), type = "closed")) +
    coord_fixed() +
    theme_void()
}
objective_space <- space_plot(data.frame(x = shapes$prob, y = shapes$mag),
                              with(example_vectors, data.frame(x1 = prob1, y1 = mag1, x2 = prob2, y2 = mag2)),
                              colors[["objective"]])
subjective_space <- space_plot(data.frame(x = prob_subjective[shapes$prob], y = mag_subjective[shapes$mag]),
                               with(example_vectors, data.frame(x1 = prob_subjective[prob1], y1 = mag_subjective[mag1],
                                                                x2 = prob_subjective[prob2], y2 = mag_subjective[mag2])),
                               colors[["subjective"]])

# The subject's decision vectors over the analysed trials (answered, practice removed): angle from the
# probability axis in degrees, and length. Subjective coordinates are range-normalised within run, as in step 5.
vectors <- subset(trials, subject == example$subject & practice == 0)
within_run <- function(x) ave(x, vectors$run, FUN = scales::rescale)
polar_coordinates <- function(dx, dy) data.frame(angle = (atan2(dy, dx) * 180 / pi) %% 360, length = sqrt(dx^2 + dy^2))
objective_vectors <- with(vectors, polar_coordinates(prob2 - prob1, mag2 - mag1))
subjective_vectors <- with(vectors, polar_coordinates(
  within_run(prelec(prob2 / 10, example$alpha)) - within_run(prelec(prob1 / 10, example$alpha)),
  within_run(mag2^example$rho) - within_run(mag1^example$rho)))

polar_plot <- function(v, color) {
  r_max <- 1.1 * max(v$length)
  highlighted <- v[c(1, 4, 5, 6), ]  # drawn in black as in the paper: the 1st, 4th, 5th and 6th analysed trials
  ggplot(v, aes(x = angle, y = length)) +
    geom_path(data = data.frame(angle = 0:360, length = r_max), linewidth = 0.35) +
    geom_segment(data = data.frame(angle = seq(0, 360, 90), length = r_max),
                 aes(xend = angle, y = 0, yend = length), linewidth = 0.35) +
    geom_segment(aes(xend = angle, y = 0, yend = length), color = color, linewidth = 0.5) +
    geom_segment(data = highlighted, aes(xend = angle, y = 0, yend = length), linewidth = 0.75) +
    geom_segment(data = highlighted, aes(xend = angle, yend = length + 0.05 * r_max), linewidth = 0.5,
                 arrow = arrow(length = unit(0.2, "cm"), type = "closed")) +
    coord_polar(theta = "x", start = 3 * pi / 2, direction = -1) +
    theme_void()
}

ggsave("results/figures/fig2e_space_objective.png", objective_space, width = 3, height = 3, dpi = 600)
ggsave("results/figures/fig2e_space_subjective.png", subjective_space, width = 3, height = 3, dpi = 600)
ggsave("results/figures/fig2e_vectors_objective.png", polar_plot(objective_vectors, colors[["objective"]]),
       width = 3, height = 3, dpi = 600)
ggsave("results/figures/fig2e_vectors_subjective.png", polar_plot(subjective_vectors, colors[["subjective"]]),
       width = 3, height = 3, dpi = 600)
