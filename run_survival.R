# Reproduce from the repository root with Rscript --vanilla run_survival.R.
# Install survival, ggplot2 and patchwork from CRAN first if needed.
library(survival)
library(ggplot2)
library(patchwork)

output <- "outputs"
dir.create(output, showWarnings = FALSE)
save_table <- function(data, name) {
  write.csv(data, file.path(output, paste0(name, ".csv")), row.names = FALSE, na = "")
}

source_data <- survival::colon
stopifnot(!anyNA(source_data[c("id", "etype")]),
          !anyDuplicated(source_data[c("id", "etype")]),
          setequal(source_data$etype, c(1, 2)))
os <- subset(source_data, etype == 2, select = c(id, rx, time, status))
stopifnot(setequal(os$id, source_data$id), !anyDuplicated(os$id),
          !anyNA(os), all(is.finite(os$time) & os$time >= 0),
          all(os$status %in% c(0, 1)), setequal(as.character(os$rx), c("Obs", "Lev", "Lev+5FU")))

arms <- c("Observation", "Levamisole", "Levamisole + 5-FU")
os$ARM <- factor(os$rx, levels = c("Obs", "Lev", "Lev+5FU"), labels = arms)
os$DEATH <- os$status == 1
days_per_year <- 365.25
fit_km <- survfit(Surv(time, DEATH) ~ ARM, data = os, conf.type = "log-log")

risk <- summary(fit_km, times = (0:8) * days_per_year, extend = TRUE)
arm_labels <- function(strata) sub("^ARM=", "", as.character(strata))
risk_table <- data.frame(ARM = arm_labels(risk$strata), YEAR = risk$time / days_per_year,
                         N_AT_RISK = risk$n.risk)
direct_counts <- mapply(function(arm, year) {
  sum(os$ARM == arm & os$time >= year * days_per_year)
}, risk_table$ARM, risk_table$YEAR)
stopifnot(all(risk_table$N_AT_RISK == direct_counts))

landmarks <- summary(fit_km, times = c(3, 5) * days_per_year, extend = FALSE)
km_arm <- arm_labels(landmarks$strata)
n_by_arm <- table(os$ARM)
deaths <- tapply(os$DEATH, os$ARM, sum)
km_results <- data.frame(
  ARM = km_arm, N_ANALYZED = as.integer(n_by_arm[km_arm]), DEATHS = as.integer(deaths[km_arm]),
  CENSORED = as.integer(n_by_arm[km_arm] - deaths[km_arm]),
  YEAR = landmarks$time / days_per_year, N_AT_RISK = landmarks$n.risk,
  SURVIVAL_PCT = 100 * landmarks$surv, CI_LOW_PCT = 100 * landmarks$lower,
  CI_HIGH_PCT = 100 * landmarks$upper
)

fit_cox <- coxph(Surv(time, DEATH) ~ ARM, data = os, ties = "efron",
                 na.action = na.fail, x = TRUE)
estimates <- summary(fit_cox)
limits <- unname(exp(confint(fit_cox)))
cox_results <- data.frame(
  CONTRAST = paste(arms[-1L], "vs Observation"), HR = unname(exp(coef(fit_cox))),
  CI_LOW = limits[, 1L], CI_HIGH = limits[, 2L],
  WALD_P = unname(estimates$coefficients[, "Pr(>|z|)"])
)
ph <- cox.zph(fit_cox, transform = "km")
ph_results <- data.frame(TERM = rownames(ph$table), CHISQ = ph$table[, "chisq"],
                         DF = ph$table[, "df"], P_VALUE = ph$table[, "p"], row.names = NULL)
stopifnot(fit_cox$n == nrow(os), fit_cox$nevent == sum(os$DEATH),
          nrow(km_results) == 2L * length(arms), !anyNA(km_results), all(is.finite(as.matrix(cox_results[-1L]))),
          all(cox_results$CI_LOW < cox_results$HR), all(cox_results$HR < cox_results$CI_HIGH))
save_table(km_results, "km_landmarks")
save_table(risk_table, "numbers_at_risk")
save_table(cox_results, "cox_overall_survival")
save_table(ph_results, "cox_ph_diagnostic")

# Plot all Kaplan-Meier steps and right-censoring marks through year 8.
# Individual event times stay in memory. Only the figure and landmark aggregates are written.
curve <- summary(fit_km, censored = TRUE)
points <- data.frame(ARM = arm_labels(curve$strata), YEAR = curve$time / days_per_year,
                     SURVIVAL = curve$surv, N_CENSORED = curve$n.censor)
end_of_display <- summary(fit_km, times = 8 * days_per_year)
points <- rbind(
  data.frame(ARM = arms, YEAR = 0, SURVIVAL = 1, N_CENSORED = 0),
  subset(points, YEAR <= 8),
  data.frame(ARM = arm_labels(end_of_display$strata), YEAR = 8,
             SURVIVAL = end_of_display$surv, N_CENSORED = 0)
)
points$ARM <- factor(points$ARM, levels = arms)
risk_table$ARM <- factor(risk_table$ARM, levels = rev(arms))

colors <- setNames(c("#334155", "#0072B2", "#C04C18"), arms)
line_types <- setNames(c("solid", "dashed", "dotdash"), arms)
axis_years <- function() scale_x_continuous(breaks = 0:8, expand = expansion(mult = 0))
arm_colors <- function() scale_colour_manual(values = colors, breaks = arms)
curve_plot <- ggplot(points, aes(YEAR, SURVIVAL, colour = ARM)) +
  geom_step(aes(linetype = ARM), direction = "hv", linewidth = 0.85) +
  geom_point(data = subset(points, N_CENSORED > 0), shape = 3, size = 1.45,
             alpha = 0.65, show.legend = FALSE) +
  scale_linetype_manual(values = line_types, breaks = arms) + arm_colors() +
  axis_years() +
  scale_y_continuous(breaks = seq(0, 1, 0.2), labels = function(x) paste0(100 * x, "%")) +
  coord_cartesian(xlim = c(-0.22, 8.22), ylim = c(0, 1), expand = FALSE) +
  labs(title = "Overall survival in resected colon cancer",
       subtitle = "Kaplan-Meier estimates by trial arm",
       x = NULL, y = "Overall survival probability", linetype = NULL, colour = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        plot.title.position = "plot", plot.title = element_text(face = "bold"))
risk_plot <- ggplot(risk_table, aes(YEAR, ARM, label = N_AT_RISK, colour = ARM)) +
  geom_text(size = 3.35, show.legend = FALSE) + arm_colors() + axis_years() +
  coord_cartesian(xlim = c(-0.22, 8.22)) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  labs(title = "Number at risk", x = "Follow-up (years)", y = NULL,
       caption = "Plus signs indicate censoring. Display through year 8. Analyses use all available follow-up.") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank(),
        plot.title = element_text(face = "bold", size = 11), plot.caption.position = "plot",
        plot.caption = element_text(hjust = 0))
figure <- curve_plot / risk_plot + plot_layout(heights = c(3.8, 1.25))
ggsave(file.path(output, "kaplan_meier_overall_survival.png"), figure,
       width = 9.2, height = 6.7, dpi = 180, bg = "white")

print(km_results, row.names = FALSE)
print(cox_results, row.names = FALSE)
print(ph_results, row.names = FALSE)
