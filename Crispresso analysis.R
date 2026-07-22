# Crispresso analysis

install.packages("readxl")
library(readxl)
library(ggplot2)

# Import table
modifications_df <- read_excel("~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 5 (sequencing)/Crispresso/Crispresso_modified_reads_table.xlsx")

modifications_df <- modifications_df |>
  dplyr::mutate(
    group = dplyr::case_when(
      sgRNA == "SCR" ~ "Scrambled control",
      sgRNA %in% c("9", "11", "14", "18", "26") ~ "TCF3 promoter guides",
      sgRNA %in% c("1", "3", "4") ~ "KLF16 region guides"
    ),
    group = factor(group, levels = c(
      "Scrambled control",
      "TCF3 promoter guides",
      "KLF16 region guides"
    ))
  )

modifications_df$sgRNA <- factor(modifications_df$sgRNA,
                   levels = c("SCR",
                              "9",
                              "11",
                              "14",
                              "18",
                              "26",
                              "1",
                              "3",
                              "4"))

ggplot(modifications_df, aes(x = sgRNA, y = modified_reads, fill = group)) +
  geom_col() +
  theme_classic() +
  labs(
    x = "Guide",
    y = "Editing efficiency (% modified reads)",
    fill = "Guide category"
  ) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5)) +
  scale_fill_manual(
    values = c(
      "Scrambled control"   = "grey",
      "TCF3 promoter guides" = "#332288",
      "KLF16 region guides"  = "#88CCEE"
    )
  )









ggplot(modifications_df, aes(x = sgRNA, y = modified_reads, fill = sgRNA)) +
  geom_col() +
  theme_classic() +
  labs(
    x = "Guide",
    y = "Editing efficiency (% modified reads)"
  ) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5)) +
  scale_fill_manual(
    values = c(
      "SCR" = "grey",
      "9"   = "#332288",
      "11"  = "#332288",
      "14"  = "#332288",
      "18"  = "#332288",
      "26"  = "#332288",
      "1" =  "#88CCEE",
      "3" = "#88CCEE",
      "4" = "#88CCEE"
    ),
    guide = "none"
  )











# Poster plot
mods_plot <- modifications_df |>
  filter(!sgRNA %in% c("1", "3", "4"))

mods_plot$sgRNA <- factor(
  mods_plot$sgRNA,
  levels = c("SCR",
             "9",
             "11",
             "14",
             "18",
             "26")
)


ggplot(mods_plot, aes(x = sgRNA, y = modified_reads, fill = sgRNA)) +
  geom_col() +
  theme_classic() +
  labs(
    x = "Guide",
    y = "Editing efficiency (% modified reads)"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(
    values = c(
      "SCR" = "grey",
      "9"   = "#225522",
      "11"  = "#225522",
      "14"  = "#225522",
      "18"  = "#225522",
      "26"  = "#225522"
    ),
    guide = "none"
  )
