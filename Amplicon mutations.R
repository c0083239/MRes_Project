# Mutations accross amplicons per guide

library(tidyverse)

files <- c(
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Input data/Crispresso_amplicon/g9.txt",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Input data/Crispresso_amplicon/g11.txt",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Input data/Crispresso_amplicon/g14.txt",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Input data/Crispresso_amplicon/g18.txt",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Input data/Crispresso_amplicon/g26.txt",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Input data/Crispresso_amplicon/SCR.txt"
)

guides <- c("SCR", "g9", "g11", "g14", "g18", "g26")

df <- map2_dfr(files, guides, ~ read_tsv(.x) %>%
                 mutate(guide = .y))

cuts <- tibble(
  guide = c("g9", "g11", "g14", "g18", "g26"),
  cut_pos = c(120, 205, 298, 387, 470)
)

ggplot(df, aes(x = Position, y = `Modified%`)) +
  geom_line(color = "steelblue") +
  geom_vline(data = cuts, aes(xintercept = cut_pos),
             linetype = "dashed", color = "red",
             inherit.aes = FALSE) +
  facet_wrap(~ guide, ncol = 2) +
  theme_classic() +
  labs(x = "Amplicon position", y = "Mutation frequency (%)")
