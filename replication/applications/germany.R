# Table 2: German reunification. Requires the CRAN package ppsynth.
library(ppsynth)
data(germany_panel)
outcomes <- c("proprights", "money", "inttrade", "regulation", "csh_g")
fit <- ppsynth(subset(germany_panel, year <= 1996), outcomes = outcomes,
               id = "id", time = "year", trunit = 8, trperiod = 1990,
               inference = TRUE)
print(fit)
stopifnot(abs(fit$realized_pooling - 16.13) < 0.01)
p <- c(fit$p_outcome, fit$p_joint_mean, fit$p_joint_max)
stopifnot(length(p) == 7, max(abs(21 * p - c(2, 5, 20, 6, 6, 4, 8))) < 1e-7)
