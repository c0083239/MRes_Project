install.packages("tidyverse")
install.packages("writexl")
library(tidyverse)
library(readxl)
library(dplyr)
library(GenomicRanges)
library(rtracklayer)
library(writexl)


# Import gRNA designs from benchling excel sheet
benchling_gRNAs <- read_excel("../Input data/gRNA designs/TCF3 promoter gRNA designs (benchling).xlsx")

# Filter for on/off target scores above 60
filtered_benchling_gRNAs <- benchling_gRNAs %>%
  filter(Specificity > 60, Efficiency > 60)

write_xlsx(filtered_benchling_gRNAs, "../Input data/gRNA designs/filtered_TCF3_promoter_gRNAs.xlsx")


# Make gRNAs into gRanges objects
grfiltered_benchling_gRNAs <- benchling_gRNAs %>%
  filter(Specificity > 60, Efficiency > 60) %>%
  mutate(
    seqnames = "chr19", 
    start    = Position,
    end      = Position + 19,
    strand   = ifelse(Strand == 1, "+", "-")
  ) %>%
  select(-Strand, -Position)
  
gRNA_gr <- makeGRangesFromDataFrame(
  grfiltered_benchling_gRNAs,
  keep.extra.columns = TRUE
)

saveRDS(gRNA_gr, file = "../Input data/gRNA designs/gRNA_gr_TCF3.rds")

# Make gRNAs into bed files
bedfiltered_benchling_gRNAs <- benchling_gRNAs %>%
  filter(Specificity > 60, Efficiency > 60) %>%
  mutate(
    chrom = "chr19", 
    chromStart = Position - 1,
    chromEnd = Position + 19,
    name = Sequence, 
    score = 0,
    strand = ifelse(Strand == 1, "-", "+"),
    Specificity = Specificity,
    Efficiency = Efficiency 
  ) %>%
select(chrom, chromStart, chromEnd, name, score, strand, Specificity, Efficiency)

for(i in 1:nrow(bedfiltered_benchling_gRNAs)) {
  write.table(bedfiltered_benchling_gRNAs[i, ],
              paste0("../Input data/gRNA designs/gRNA", i, ".bed"), 
              row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
}

# Make gRNAs into fasta files
headers <- paste0(">gRNA_", seq_len(nrow(filtered_benchling_gRNAs)))
fasta_lines <- as.vector(rbind(headers, filtered_benchling_gRNAs$Sequence))
writeLines(fasta_lines, "../Input data/gRNA designs/gRNAs.fasta")


# gRNAs as CSV for benchling annotation
gRNA_csv <- data.frame(
  Name = paste0("gRNA_", seq_len(nrow(filtered_benchling_gRNAs))),
  Feature = filtered_benchling_gRNAs$Sequence,
  Type = "sgRNA"
)
write.csv(gRNA_csv, "../Results/gRNA.csv", 
          row.names = FALSE, quote = TRUE)


# gRNA footprints
gRNA_footprints60 <- resize(gRNA_gr, width = 60, fix = "center")
export(gRNA_footprints60, "../Results/gRNAs/gRNA_footprints60_TCF3.bed")

#-------------------------
# KLF16 gRNAs
#-------------------------

# Import gRNA designs from benchling excel sheet
benchling_gRNAs <- read_excel("../Input data/gRNA designs/KLF16 gRNA designs (benchling).xlsx")

# Filter for on/off target scores above 60
filtered_benchling_gRNAs <- benchling_gRNAs %>%
  filter(`Specificity score` > 60, `Efficiency score` > 60)

write_xlsx(filtered_benchling_gRNAs, "../Input data/gRNA designs/filtered_KLF16_gRNAs.xlsx")


# Make gRNAs into gRanges objects
grfiltered_benchling_gRNAs <- filtered_benchling_gRNAs %>%
  mutate(
    seqnames = "chr19", 
    start    = Position - 1,
    end      = Position + 1,
    strand   = ifelse(Strand == 1, "+", "-")
  ) %>%
  select(-Strand, -Position)

gRNA_gr <- makeGRangesFromDataFrame(
  grfiltered_benchling_gRNAs,
  keep.extra.columns = TRUE
)

saveRDS(gRNA_gr, file = "../Input data/gRNA designs/gRNA_gr_KLF16.rds")

# Make gRNAs into bed files
bedfiltered_benchling_gRNAs <- filtered_benchling_gRNAs %>%
  mutate(
    chrom = "chr19", 
    chromStart = Position - 2,
    chromEnd = Position,
    name = Sequence, 
    score = 0,
    strand = ifelse(Strand == 1, "-", "+"),
  ) %>%
  select(chrom, chromStart, chromEnd, name, score, strand)

for(i in 1:nrow(bedfiltered_benchling_gRNAs)) {
  write.table(bedfiltered_benchling_gRNAs[i, ],
              paste0("../Input data/gRNA designs/KLF16/KLF16_gRNA", i, ".bed"), 
              row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
  }

export(gRNA_gr, "../Input data/gRNA designs/KLF16/KLF16_all_gRNAs.bed")

gRNA_footprints60 <- resize(gRNA_gr, width = 60, fix = "center")
export(gRNA_footprints60, "../Input data/gRNA designs/KLF16/gRNA_footprints60_KLF16.bed")

# Make gRNAs into fasta files
headers <- paste0(">gRNA_", seq_len(nrow(filtered_benchling_gRNAs)))
fasta_lines <- as.vector(rbind(headers, filtered_benchling_gRNAs$Sequence))
writeLines(fasta_lines, "../Input data/gRNA designs/KLF16_gRNAs.fasta")


# gRNAs as CSV for benchling annotation
gRNA_csv <- data.frame(
  Name = paste0("gRNA_", seq_len(nrow(filtered_benchling_gRNAs))),
  Feature = filtered_benchling_gRNAs$Sequence,
  Type = "sgRNA"
)
write.csv(gRNA_csv, "../Results/KLF16_gRNA.csv", 
          row.names = FALSE, quote = TRUE)


#-------------------------
# DOT1L gRNAs (not done yet)
#-------------------------

# Import gRNA designs from benchling excel sheet
benchling_gRNAs <- read_excel("../Input data/gRNA designs/KLF16 gRNA designs (benchling).xlsx")

# Filter for on/off target scores above 60
filtered_benchling_gRNAs <- benchling_gRNAs %>%
  filter(`Specificity score` > 60, `Efficiency score` > 60)

write_xlsx(filtered_benchling_gRNAs, "../Input data/gRNA designs/filtered_KLF16_gRNAs.xlsx")


# Make gRNAs into gRanges objects
grfiltered_benchling_gRNAs <- filtered_benchling_gRNAs %>%
  mutate(
    seqnames = "chr19", 
    start    = Position - 1,
    end      = Position + 1,
    strand   = ifelse(Strand == 1, "+", "-")
  ) %>%
  select(-Strand, -Position)

gRNA_gr <- makeGRangesFromDataFrame(
  grfiltered_benchling_gRNAs,
  keep.extra.columns = TRUE
)

saveRDS(gRNA_gr, file = "../Input data/gRNA designs/gRNA_gr_KLF16.rds")

# Make gRNAs into bed files
bedfiltered_benchling_gRNAs <- filtered_benchling_gRNAs %>%
  mutate(
    chrom = "chr19", 
    chromStart = Position - 2,
    chromEnd = Position,
    name = Sequence, 
    score = 0,
    strand = ifelse(Strand == 1, "-", "+"),
  ) %>%
  select(chrom, chromStart, chromEnd, name, score, strand)

for(i in 1:nrow(bedfiltered_benchling_gRNAs)) {
  write.table(bedfiltered_benchling_gRNAs[i, ],
              paste0("../Input data/gRNA designs/KLF16/KLF16_gRNA", i, ".bed"), 
              row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
}

# Make gRNAs into fasta files
headers <- paste0(">gRNA_", seq_len(nrow(filtered_benchling_gRNAs)))
fasta_lines <- as.vector(rbind(headers, filtered_benchling_gRNAs$Sequence))
writeLines(fasta_lines, "../Input data/gRNA designs/KLF16_gRNAs.fasta")


# gRNAs as CSV for benchling annotation
gRNA_csv <- data.frame(
  Name = paste0("gRNA_", seq_len(nrow(filtered_benchling_gRNAs))),
  Feature = filtered_benchling_gRNAs$Sequence,
  Type = "sgRNA"
)
write.csv(gRNA_csv, "../Results/KLF16_gRNA.csv", 
          row.names = FALSE, quote = TRUE)


# gRNA footprints
gRNA_footprints60 <- resize(gRNA_gr, width = 60, fix = "center")
export(gRNA_footprints60, "../Results/gRNAs/gRNA_footprints60_TCF3.bed")

  