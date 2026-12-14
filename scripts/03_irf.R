library(tidyverse)
library(coda)

post <- readRDS("results/posterior_draws.rds")
labels <- c(gdp = "Real GDP (%)", infl = "Inflation (pp, annualized)", rate = "1-year Treasury yield (pp)")

all_irf <- do.call(rbind, lapply(post$irfs, function(a) {
  expand.grid(draw = seq_len(dim(a)[1]), h = 0:post$H, var = post$vars, stringsAsFactors = FALSE) %>%
    mutate(value = as.vector(a))
}))

irf_summary <- all_irf %>%
  group_by(var, h) %>%
  summarise(
    median = median(value),
    lo90 = quantile(value, 0.05), hi90 = quantile(value, 0.95),
    lo68 = quantile(value, 0.16), hi68 = quantile(value, 0.84),
    prob_negative = mean(value < 0),
    .groups = "drop"
  ) %>%
  mutate(var = factor(labels[var], levels = labels))

write_csv(irf_summary, "results/irf_summary.csv")

p_irf <- ggplot(irf_summary, aes(h)) +
  geom_ribbon(aes(ymin = lo90, ymax = hi90), fill = "#82AFD3", alpha = 0.35) +
  geom_ribbon(aes(ymin = lo68, ymax = hi68), fill = "#82AFD3", alpha = 0.7) +
  geom_line(aes(y = median), color = "#011F5B", linewidth = 1) +
  geom_hline(yintercept = 0, color = "#990000", linetype = "dashed") +
  facet_wrap(~ var, scales = "free_y", nrow = 1) +
  labs(
    title = "Responses to a 1 percentage point surprise rise in the 1-year Treasury yield",
    subtitle = "Posterior median, 68% and 90% credible intervals",
    x = "Quarters after the shock", y = NULL
  ) +
  theme_minimal() +
  theme(strip.text = element_text(face = "bold"))

ggsave("results/fig1_irf.png", p_irf, width = 10, height = 3.8, dpi = 200)

trace_data <- map_dfr(1:length(post$monitor), function(c) {
  as_tibble(as.matrix(post$monitor[[c]])) %>%
    mutate(iteration = row_number(), chain = paste("Chain", c))
}) %>%
  select(iteration, chain, `Policy shock size (pp)`, `GDP response after 8 quarters`) %>%
  pivot_longer(-c(iteration, chain))

p_trace <- ggplot(trace_data, aes(iteration, value, color = chain)) +
  geom_line(linewidth = 0.2, alpha = 0.7) +
  facet_wrap(~ name, scales = "free_y", ncol = 1) +
  scale_color_manual(values = c("Chain 1" = "#011F5B", "Chain 2" = "#990000")) +
  labs(title = "Trace plots of two MCMC chains", x = "Iteration after burn-in", y = NULL, color = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("results/fig2_trace.png", p_trace, width = 8, height = 5, dpi = 200)

print(irf_summary %>% filter(h %in% c(0, 4, 8, 12, 20)) %>% select(var, h, median, lo68, hi68, prob_negative), n = Inf)
