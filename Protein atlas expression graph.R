# Protein atlas expression graph
library(readxl)  
library(dplyr)   
library(ggplot2) 

# Import values
results_df <- read_excel("../../Write up/Figure 2 (motifs-guides)/Targeted TFs/Protein_atlas_expression.xlsx")

results_df <- results_df %>%
  mutate(TF = factor(TF, levels = c("MAZ","KLF5", "SP1", "STAT1", "YY1", "MEF2B", "SPI1", "MAX", "MXI", "MYC", "ETS1", "ELK1")))

# Plot normal graph
ggplot(results_df, aes(x = TF, y = expression)) +
  geom_col(fill = "#332288") +
  scale_y_continuous(trans = "log2") +
  labs(
    x = "",
    y = "Expression (nTMP)",
    title = "Expression of Targeted Transcription Factors"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )










# qPCR results
ggplot(results_df, aes(x = TF, y = expression, fill = cell_line)) +
  geom_col(position = "dodge") +
  theme_bw() +
  labs(
    x = "Transcription Factor",
    y = expression(2^{"-" * Delta * Delta * C[t]} ~ "(Expresssion relative to GM12878)"),
    fill = "Cell line",
    title = "Relative expression by TF"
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
  )