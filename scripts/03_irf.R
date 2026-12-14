library(tidyverse)
library(coda)

fits <- readRDS("results/posterior_draws.rds")
sample_labels <- c(early = "1965-2007, federal funds rate", recent = "1985-2026, 1-year Treasury yield")
var_labels <- c(gdp = "Real GDP (%)", infl = "Inflation (pp, annualized)", rate = "Interest rate (pp)")

all_irf <- imap_dfr(fits, function(f, name) {
  map_dfr(f$irfs, function(a) {
    expand.grid(draw = seq_len(dim(a)[1]), h = 0:f$H, var = f$vars, stringsAsFactors = FALSE) %>%
      mutate(value = as.vector(a))
  }) %>%
    mutate(sample = name)
})

irf_summary <- all_irf %>%
  group_by(sample, var, h) %>%
  summarise(
    median = median(value),
    lo90 = quantile(value, 0.05), hi90 = quantile(value, 0.95),
    lo68 = quantile(value, 0.16), hi68 = quantile(value, 0.84),
    prob_negative = mean(value < 0),
    .groups = "drop"
  )

write_csv(irf_summary, "results/irf_summary.csv")

plot_irf <- function(name) {
  irf_summary %>%
    filter(sample == name) %>%
    mutate(var = factor(var_labels[var], levels = var_labels)) %>%
    ggplot(aes(h)) +
    geom_ribbon(aes(ymin = lo90, ymax = hi90), fill = "#82AFD3", alpha = 0.35) +
    geom_ribbon(aes(ymin = lo68, ymax = hi68), fill = "#82AFD3", alpha = 0.7) +
    geom_line(aes(y = median), color = "#011F5B", linewidth = 1) +
    geom_hline(yintercept = 0, color = "#990000", linetype = "dashed") +
    facet_wrap(~ var, scales = "free_y", nrow = 1) +
    labs(
      title = paste0("Responses to a 1 percentage point surprise rate rise, ", sample_labels[name]),
      subtitle = "Posterior median, 68% and 90% credible intervals",
      x = "Quarters after the shock", y = NULL
    ) +
    theme_minimal() +
    theme(strip.text = element_text(face = "bold"))
}

ggsave("results/fig1_irf_early.png", plot_irf("early"), width = 10, height = 3.8, dpi = 200)
ggsave("results/fig2_irf_recent.png", plot_irf("recent"), width = 10, height = 3.8, dpi = 200)

trace_data <- map_dfr(seq_along(fits$early$monitor), function(c) {
  as_tibble(as.matrix(fits$early$monitor[[c]])) %>%
    mutate(iteration = row_number(), chain = paste("Chain", c))
}) %>%
  select(iteration, chain, `Policy shock size (pp)`, `GDP response after 8 quarters`) %>%
  pivot_longer(-c(iteration, chain))

p_trace <- ggplot(trace_data, aes(iteration, value, color = chain)) +
  geom_line(linewidth = 0.2, alpha = 0.7) +
  facet_wrap(~ name, scales = "free_y", ncol = 1) +
  scale_color_manual(values = c("Chain 1" = "#011F5B", "Chain 2" = "#990000")) +
  labs(title = "Trace plots of two MCMC chains, 1965-2007 sample", x = "Iteration after burn-in", y = NULL, color = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("results/fig3_trace.png", p_trace, width = 8, height = 5, dpi = 200)

print(irf_summary %>% filter(h %in% c(0, 4, 8, 12, 20)) %>% select(sample, var, h, median, lo68, hi68, prob_negative), n = Inf)
