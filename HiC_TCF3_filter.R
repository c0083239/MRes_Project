# Filtering PreB697 HiC data for TCF3 interactions only

library(dplyr)

HiC <- read.table("~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/N_Brittain_Enhancer_data_upload_200426/Interaction data/Promoter Capture Hi-C/Barnett_et_al_2023_PreB697_PCHiC/Barnett_etal_2023_PreB697_PCHiC_hg38.bedpe")

HiC <- HiC %>%
  filter(V1 == "chr19", V2 >= 1634000, V3 <= 1658000)

HiC <- HiC[
  (HiC$V1 == "chr19" & HiC$V2 >= 1636000 & HiC$V2 <= 1656000) |
    (HiC$V4 == "chr19" & HiC$V5 >= 1636000 & HiC$V5 <= 1656000),
]

write.table(
  HiC,
  "../Results/PreB697_HiC.bedpe",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)
