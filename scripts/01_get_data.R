library(tidyverse)
library(tidyquant)

raw <- tq_get(c("GDPC1", "GDPDEF", "FEDFUNDS"), get = "economic.data",
              from = "1959-01-01", to = "2007-12-31")

quarterly <- raw %>%
  mutate(date = floor_date(date, "quarter")) %>%
  group_by(symbol, date) %>%
  summarise(value = mean(price), .groups = "drop") %>%
  pivot_wider(names_from = symbol, values_from = value) %>%
  arrange(date) %>%
  transmute(
    date,
    gdp = 100 * log(GDPC1),
    infl = 400 * (log(GDPDEF) - lag(log(GDPDEF))),
    ffr = FEDFUNDS
  ) %>%
  filter(date >= as.Date("1965-01-01")) %>%
  drop_na()

dir.create("data", showWarnings = FALSE)
write_csv(quarterly, "data/macro_quarterly.csv")
cat("Saved", nrow(quarterly), "quarters:", format(min(quarterly$date)), "to", format(max(quarterly$date)), "\n")
