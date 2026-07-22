# qPCR result graphs

install.packages("readxl")
install.packages("dplyr")
install.packages("ggplot2")
library(readxl)
library(dplyr)
library(ggplot2)


# F1R7
# Import results
results_df <- read_excel("../../Write up/Figure 6 (expression)/qPCR/F1R7_results.xlsx")

# Calculate dCt,ddCt and rel_expr

results_df <- results_df %>%
  mutate(
    dCt = target_ct - ref_ct,
    ddCt = dCt - dCt[cDNA == "SCR"],
    rel_expr = 2^(-ddCt)
  ) %>%
  filter(group != "SCR")

results_df$group <- factor(
  results_df$group,
  levels = c("9", "11", "14", "18", "26")
)

# Plot
ggplot(results_df, aes(x = factor(group), y = rel_expr, fill = factor(population))) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
  coord_cartesian(clip = "off") +
  annotate(
    "text",
    x = Inf,
    y = 1,
    label = "SCR",
    hjust = -0.2,
    vjust = -0.5
  ) +
  scale_fill_manual(values = c("1" = "#882255", "2" = "#CC6677")) +
  theme_bw() +
  labs(x = "Guide", 
       y = expression(2^{"-" * Delta * Delta * C[t]} ~ "(Expresssion relative to SCR)"),
       fill = "Replicate",
       title = "Relative expression of TCF3::PBX1 in PreB697 transduced cells",
       ) +
  theme(
    axis.text.x = element_text(hjust = 0.5, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  )
  
  
# WT TCF3

results_df <- read_excel("../../Write up/Figure 6 (expression)/qPCR/WT_TCF3_results.xlsx")
results_df <- results_df %>%
  mutate(
    dCt = target_ct - ref_ct,
    ddCt = dCt - dCt[cDNA == "SCR"],
    rel_expr = 2^(-ddCt)
  ) %>%
  filter(group != "SCR")

results_df$group <- factor(
  results_df$group,
  levels = c("9", "11", "14", "18", "26"))

ggplot(results_df, aes(x = factor(group), y = rel_expr, fill = factor(population))) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
  coord_cartesian(clip = "off") +
  annotate(
    "text",
    x = Inf,
    y = 1,
    label = "SCR",
    hjust = -0.2,
    vjust = -0.5
  ) +
  scale_fill_manual(values = c("1" = "#999933", "2" = "#DDCC77")) +
  theme_bw() +
  labs(x = "Guide", 
       y = expression(2^{"-" * Delta * Delta * C[t]} ~ "(Expresssion relative to SCR)"),
       fill = "Replicate",
       title = "Relative expression of TCF3::PBX1 in PreB697 transduced cells",
  ) +
  theme(
    axis.text.x = element_text(hjust = 0.5, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  )






# Old plot
ggplot(results_df, aes(x = factor(group), y = rel_expr, fill = factor(population))) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
  scale_fill_manual(values = c("1" = "#117733", "2" = "#999933")) +
  theme_bw() +
  labs(x = "Guide", 
       y = expression (2^-ΔΔCt), 
       fill = "Replicate",
       title = "Relative expression of WT TCF3 in PreB697 transduced cells",
  ) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11))

