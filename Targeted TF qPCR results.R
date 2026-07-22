# Interpreting target TF qPCR results

install.packages("readxl")
install.packages("dplyr")
install.packages("ggplot2")
library(readxl)
library(dplyr)
library(ggplot2)

# Import results
results_df <- read_excel("../../Write up/Figure 2 (motifs-guides)/Targeted TFs/Targeted_TF_results.xlsx")

# Calculate delta ct
results_df <- results_df %>%
  mutate(delta_ct = target_ct - ref_ct,
         rel_expr = 2^(-delta_ct),
         TF = factor(TF, levels = c("MAZ", "KLF5", "SP1", "STAT1", "YY1", "MEF2B", "SPI1", "MAX", "MXI", "MYC", "ETS1", "ELK1")),
         cell_line = factor(cell_line, levels = c("GM12878", "PreB697", "HAL-01"))
         )

# Calculate delta delta CT compared to GM
ddct_df <- results_df %>%
  group_by(TF) %>%
  mutate(
    delta_delta_ct =
      delta_ct -
      delta_ct[cell_line == "GM12878"]
  ) %>%
  ungroup()

ddct_df <- ddct_df %>%
  mutate(fold_change = 2^(-delta_delta_ct),
         log2FC = -delta_delta_ct)

ddct_plot <- ddct_df %>%
  filter(cell_line != "GM12878")

ggplot(ddct_plot, aes(x = TF, y = log2FC, fill = cell_line)) +
  geom_col(position = "dodge") +
  theme_bw() +
  labs(
    x = "Transcription Factor",
    y = expression("log"[2] * "FC (Expresssion relative to GM12878)"),
    fill = "Cell line",
    title = "Relative Expression of Targeted TFs in Cell Lines"
  ) +
  scale_fill_manual(values = c(
    PreB697  = "#332288",
    `HAL-01` = "#AA4499")) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
    ) + 
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50")

# stop

















# Plot
# Linear (2^-deltaCT)
ggplot(results_df,
       aes(x = TF, y = rel_expr, fill = cell_line)) +
  geom_col(position = position_dodge(width = 0.9)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom") +
  labs(x = "Transcription Factor",
       y = "Relative Expression (2^-ΔCT)",
       fill = "Cell line") +
  scale_fill_manual(values = c(
    GM12878 = "#009E73", 
    PreB697  = "#D55E00",
    `HAL-01` = "#0072B2"
  ))

# Logged (delta CT value)
ggplot(results_df,
       aes(x = TF, y = delta_ct, fill = cell_line)) +
  geom_col(position = position_dodge(width = 0.9)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom") +
  labs(x = "Transcription Factor",
       y = "Normalized Ct (ΔCt)",
       fill = "Cell line") +
  scale_fill_manual(values = c(
    GM12878 = "#009E73", 
    PreB697  = "#D55E00",
    `HAL-01` = "#0072B2"
  ))










