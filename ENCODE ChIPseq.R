install.packages("tidyverse")
library(tidyverse)
library(stringr)
install.packages("clipr")
library(clipr)

# Download urls from encode and filter for just .bed files
urls <- readLines("../Data/Encode TF ChIP-seq/files.txt")[-1]
bed_urls <- grep("\\.bed\\.gz$", urls, value = TRUE)
for (u in bed_urls) {
  download.file(u,
                destfile = file.path("bed_files", basename(u)),
                mode = "wb")
}

# Download metadata file from encode and turn into tibble
metadata <- read_tsv("../Data/Encode TF ChIP-seq/metadata.tsv")
# Save metadata tibble to files (so it can be used in other scripts)
saveRDS(metadata, "../Data/Encode TF ChIP-seq/metadata_tibble")


# Vector of file accessions for TFs found in the TCF3 promoter in igv
accessions <- c(
  "ENCFF002XEC",
  "ENCFF003ZLG",
  "ENCFF013QNV",
  "ENCFF038AVV",
  "ENCFF053UZX",
  "ENCFF063KLF",
  "ENCFF068YYR",
  "ENCFF099PYR",
  "ENCFF107UMF",
  "ENCFF113VGD",
  "ENCFF131ALE",
  "ENCFF141SMI",
  "ENCFF141SMI",
  "ENCFF146SYU",
  "ENCFF146SYU",
  "ENCFF154RAJ",
  "ENCFF156MUM",
  "ENCFF164MPE",
  "ENCFF170IZO",
  "ENCFF170IZO",
  "ENCFF171FMR",
  "ENCFF214XPD",
  "ENCFF238UKB",
  "ENCFF250FJC",
  "ENCFF277FJJ",
  "ENCFF294IGP",
  "ENCFF303GOQ",
  "ENCFF346JDW",
  "ENCFF351VXQ",
  "ENCFF376AEL",
  "ENCFF402DQD",
  "ENCFF432PLY",
  "ENCFF436SJS",
  "ENCFF445XYV",
  "ENCFF446ZSX",
  "ENCFF448JWW",
  "ENCFF467VSF",
  "ENCFF479HJF",
  "ENCFF502IPK",
  "ENCFF506SOD",
  "ENCFF511HZB",
  "ENCFF511QTQ",
  "ENCFF511QTQ",
  "ENCFF519BGX",
  "ENCFF519PDZ",
  "ENCFF531CLQ",
  "ENCFF535TAL",
  "ENCFF568AZT",
  "ENCFF571DGT",
  "ENCFF600LZY",
  "ENCFF626EEU",
  "ENCFF626TYH",
  "ENCFF631RZH",
  "ENCFF637UJN",
  "ENCFF637UJN",
  "ENCFF639KLW",
  "ENCFF652GOE",
  "ENCFF652GOE",
  "ENCFF660PIB",
  "ENCFF712JXT",
  "ENCFF718TWQ",
  "ENCFF723ZRN",
  "ENCFF744QAC",
  "ENCFF753HYW",
  "ENCFF785MSW",
  "ENCFF819VMH",
  "ENCFF844GNV",
  "ENCFF845VSZ",
  "ENCFF847AAV",
  "ENCFF854NOE",
  "ENCFF855PXT",
  "ENCFF862GDZ",
  "ENCFF876CUT",
  "ENCFF878FBM",
  "ENCFF884QQW",
  "ENCFF886PSD",
  "ENCFF887WLX",
  "ENCFF896SEI",
  "ENCFF912OPT",
  "ENCFF927IGC",
  "ENCFF934JFA",
  "ENCFF937QTP",
  "ENCFF946JFA",
  "ENCFF963DVH",
  "ENCFF968MBN",
  "ENCFF973ACG",
  "ENCFF973FKS",
  "ENCFF992IBT"
)

# Neither of these are actually needed
#Filter metadata to just bed files
bed_files <- metadata %>%
  filter(`File type` == "bed")
# Filter metadata File accession column by relevant file accessions
filtered_files <- metadata %>%
  filter(`File accession` %in% accessions)

# Use list of relevant file accessions and add on particular columns from metadata
accessions_tbl <- tibble(`File accession` = accessions)
igv_data <- accessions_tbl %>%
  left_join(
    metadata %>%
      select(`File accession`,
             `Experiment accession`,
             `Experiment target`,
             `Biosample term name`,
             `Biosample type`,
             `Biosample organism`),
    by = "File accession"
  )

# Copy into excel
write_clip(igv_data)

# Import excel (eg. sequences) into R
library(readxl)
excel <- read_excel("../Results/Encode TFBS.xlsx")

# Make new column with transcription factor names (without -human)
excel <- excel %>%
  mutate(`Transcription factor` = str_remove(`Experiment target`, "-human"))


# Make each sequence into a fasta file
for (i in seq_len(nrow(excel))) {
  
  file_accession <- excel$`File accession`[i]
  experiment_accession <- excel$`Experiment accession`[i]
  transcription_factor <- excel$`Transcription factor`[i]
  sequence  <- excel$`DNA sequence`[i]
  
  fasta_file <- file.path("../Data/Encode TF ChIP-seq/fasta_files", paste0(transcription_factor, file_accession, experiment_accession, ".fasta"))
  
  writeLines(
    c(
      paste0(">", transcription_factor),
      sequence
    ),
    fasta_file
  )
}


for (i in seq_len(nrow(excel))) {
  
  file_accession <- excel$`File accession`[i]
  experiment_accession <- excel$`Experiment accession`[i]
  transcription_factor <- excel$`Transcription factor`[i]
  sequence  <- excel$`DNA sequence`[i]
  
  fasta_file <- file.path(
    "../Data/Encode TF ChIP-seq/fasta_files",
    paste0(transcription_factor, file_accession, experiment_accession, ".fasta")
  )
  
  writeLines(
    c(
      paste0(">", transcription_factor),
      sequence
    ),
    fasta_file
  )
}
