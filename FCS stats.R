
install.packages("BiocManager")
BiocManager::install("flowCore")
install.packages("writexl")
install.packages("readxl")
library(flowCore)
library(writexl)
library(readxl)


#install.packages("flextable")
#install.packages("gt")
#install.packages("webshot2")
#library(flextable)
#library(gt)
#library(webshot2)


# Import FCS file

#SCR
SCR_fcs <- read.FCS("/Users/lnoursadeghi/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa\ Russell\'s\ files\ -\ Lucy\ Noursadeghi/Wet\ lab/TCF3\ promoter\ gRNAs/Flow\ cytometry/PreB697_SCR_GFPvsCas9.fcs")
SCR_df <- as.data.frame(exprs(SCR_fcs))
cor.test(SCR_df$`BL1-A`, SCR_df$`RL1-A`, method = "pearson")

#gRNA9
SCR_fcs <- read.FCS("~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/g9 Cas9xGFP.fcs")
SCR_df <- as.data.frame(exprs(SCR_fcs))
cor.test(SCR_df$`BL1-A`, SCR_df$`RL1-A`, method = "pearson")


# All files in 1
# Vector of files
files <- c(
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/gRNA1.fcs",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/gRNA3.fcs",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/gRNA4.fcs",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/gRNA9.fcs",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/gRNA11.fcs",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/gRNA14.fcs",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/gRNA18.fcs",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/gRNA26.fcs",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data/SCR.fcs"
)

#folder_path <- path.expand("~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/Correlation data")
#files <- list.files(path = folder_path, pattern = "\\.fcs$", full.names = TRUE)
  
results_df <- data.frame()

for (i in files) {
  CR_fcs <- read.FCS(i)
  SCR_df <- as.data.frame(exprs(CR_fcs))
  ct <- cor.test(SCR_df$`BL1-A`, SCR_df$`RL1-A`, method = "pearson")
  
  results_df <- rbind(
    results_df,
    data.frame(
      guide = sub("\\.fcs$", "", basename(i)),
      n_events = nrow(SCR_df),
      cor = as.numeric(ct$estimate),
      p_value = format.pval(ct$p.value, digits = 3, eps = 2.2e-16)
    )
  )
}

GFP <- read_excel("~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/GFP.xlsx")
results_df <- merge(results_df, GFP, by = "guide", all = TRUE)

order <- c("WT", "SCR", "gRNA9", "gRNA11", "gRNA14", "gRNA18", "gRNA26", "gRNA1", "gRNA3", "gRNA4")
results_df$guide <- factor(results_df$guide, levels = order)
results_df <- results_df[order(results_df$guide), ]

write_xlsx(results_df, "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/results_table.xlsx")

# -------------------------------------------------------
table <- results_df |>
  gt() |>
  tab_options(
    table.font.size = px(12),
    heading.border.bottom.color = "black",
    table.border.top.width = px(1),
    table.border.bottom.width = px(1),
    column_labels.border.bottom.width = px(1)
  )

gtsave(table, "../../Write up/Figure 4 (transduction)/FCS express/correlation_table.png")

# Flextable
ft <- flextable(results_df)
save_as_docx(ft, path = "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 4 (transduction)/FCS express/correlation_table.docx")

# Upper/lower CIs
ci_lower = ct$conf.int[1],
ci_upper = ct$conf.int[2]