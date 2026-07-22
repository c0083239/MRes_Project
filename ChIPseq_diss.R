# Import ENCODE ChIP-seq peaks
# Filter for gene of interest (instead of TCF3 promoter)
# Find motifs within the sequence of those peaks

install.packages(c(
  "tidyverse",
  "writexl",
  "BiocManager"
))

BiocManager::install(c(
  "GenomicRanges",
  "IRanges",
  "rtracklayer",
  "Biostrings",
  "BSgenome.Hsapiens.UCSC.hg38",
  "JASPAR2020",
  "motifmatchr",
  "TFBSTools"
))

library(tidyverse)
library(tibble)
library(dplyr)
library(readr)
library(writexl)
library(readxl)
library(rtracklayer)
library(GenomicRanges)
library(IRanges)
library(BSgenome.Hsapiens.UCSC.hg38)
library(Biostrings)
library(JASPAR2020)
library(TFBSTools)
library(motifmatchr)


# Download urls from encode and filter for just .bed files
urls <- readLines("../Input Data/Encode TF ChIP-seq/files.txt")[-1]
bed_urls <- grep("\\.bed\\.gz$", urls, value = TRUE)
for (u in bed_urls) {
  download.file(u,
                destfile = file.path("bed_files", basename(u)),
                mode = "wb")
}

# Import bed files as GRanges
dir_path  <- "../Input Data/Encode TF ChIP-seq/bed_files"
bed_paths <- list.files(
  path       = dir_path,
  pattern    = "\\.bed\\.gz$",
  full.names = TRUE
)

gr_list <- lapply(bed_paths, function(f) import(f, format = "narrowPeak"))
names(gr_list) <- sub("\\.bed\\.gz$", "", basename(bed_paths))

# Filter for peaks in gene of interest
gene <- GRanges(
  seqnames = "chr19",
  ranges   = IRanges(
    start = 1852300L,
    end   = 1863600L
  ),
  strand   = "-"            
)

#KLF16: 1852300-1863600
#GNA11: 3094300-3124000 +
#DOT1L: 2163900-2232600 +

gr_gene_merged_list <- lapply(gr_list, function(gr) {
  gene_hits   <- findOverlaps(gr, gene)
  gr_hit <- gr[queryHits(gene_hits)]
  GenomicRanges::reduce(gr_hit)
})

# Export all peaks as one merged BED
all_peaks_gr <- unlist(GRangesList(gr_gene_merged_list))
export.bed(all_peaks_gr, "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 2 (motifs-guides)/Script outputs/TCF3_merged_peaks.bed")

# Make a gene_tibble with gr_list and added details from ENCODE metadata
metadata <- readRDS("../Input Data/Encode TF ChIP-seq/metadata_tibble")

gene_tibble <- tibble(filename = names(gr_gene_merged_list)) %>%
  left_join(
    metadata %>% 
      select(`File accession`,
             `Experiment accession`,
             `Experiment target`,
             `Biosample term name`,
             `Biosample type`,
             `Biosample organism`),
    by = c("filename" = "File accession")
  ) %>%
  rowwise() %>%
  mutate(
    gr_df = list(as.data.frame(gr_gene_merged_list[[filename]]))
  ) %>%
  unnest(gr_df) %>%
  mutate(
    seqnames = as.character(seqnames),
    start    = start,
    end      = end,
    `Transcription factor` = str_remove(`Experiment target`, "-human")
  ) %>%
  select(filename, seqnames, start, end, 
         `Transcription factor`, `Experiment accession`, `Experiment target`,
         `Biosample term name`, `Biosample type`, `Biosample organism`)


# Use getSeq to extract DNA sequence for each range from Hsapiens.UCSC.hg38
gene_tibble <- gene_tibble %>%
  rowwise() %>% 
  mutate(
    sequence = as.character(
      getSeq(Hsapiens, seqnames, start, end)
    )
  ) %>%
  ungroup()


# Put ChIP-seq sequences together named by TF, file and experiment accession
gene_chipseq_seqs <- DNAStringSet(gene_tibble$sequence)
headers <- paste(gene_tibble$`Transcription factor`)
names(gene_chipseq_seqs) <- headers

writeXStringSet(gene_chipseq_seqs, "../Input Data/Encode TF ChIP-seq/gene_chipseq_seqs.fa")


# Find motifs using JASPAR
gene_chipseq_tfs <- unique(gene_tibble$`Transcription factor`)

opts <- list(
  collection = "CORE",
  tax_group  = "vertebrates",
  name       = gene_chipseq_tfs
)

pfm_list <- getMatrixSet(JASPAR2020, opts = opts)
pwm_list <- toPWM(pfm_list)

gene_hits <- searchSeq(
  x         = pwm_list,
  subject   = gene_chipseq_seqs,
  seqname   = names(gene_chipseq_seqs),
  min.score = "90%",
  strand    = "*"
)

gene_hits_df <- do.call(rbind, lapply(gene_hits, as.data.frame)) %>%
  mutate(length = end - start + 1) %>%
  select(seqnames, ID, TF, start, end, strand, siteSeqs)
write_xlsx(gene_hits_df, "../Results/TFmotif_gene_hits.xlsx")


# Make motifs into gRanges using matchMotifs
chip_peaks <- reduce(unlist(GRangesList(gr_gene_merged_list)))
chip_peaks <- keepSeqlevels(chip_peaks, "chr19", pruning.mode = "coarse")
gene <- keepSeqlevels(gene, "chr19", pruning.mode = "coarse")

motif_results <- lapply(names(gr_gene_merged_list), function(fn) {
  gr <- gr_gene_merged_list[[fn]]
  if (length(gr) == 0) return(NULL)
  
  matchMotifs(
    pwms     = pwm_list,
    subject  = gr,
    genome   = BSgenome.Hsapiens.UCSC.hg38,
    out      = "positions",
    p.cutoff = 0.0005
  )
})

saveRDS(motif_results, "../Results/motif_results_KLF16_region.rds")

names(motif_results) <- names(gr_gene_merged_list)

motif_df <- bind_rows(lapply(names(motif_results), function(nm) {
  gr <- motif_results[[nm]]
  if (is.null(gr) || length(gr) == 0) return(NULL)
  
  df <- as.data.frame(gr)
  df$peak_id <- nm
  df
}))

motif_tf_map <- tibble(
  motif = names(pfm_list),
  TF_name = sapply(pfm_list, function(x) x@name)
)

motif_df <- motif_df %>%
  left_join(motif_tf_map, by = c("group_name" = "motif"))


# Make a bed file with motifs for each TF
dir.create("~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 2 (motifs-guides)/Script outputs/TCF3_motifs 0.01")

for (tf in unique(motif_df$TF_name)) {
  df_tf <- motif_df %>% filter(TF_name == tf)
  if (nrow(df_tf) == 0) next
  
  gr_tf <- GRanges(
    seqnames = df_tf$seqnames,
    ranges   = IRanges(start = df_tf$start, end = df_tf$end),
    strand   = df_tf$strand
  )
  
  tf_safe <- gsub("[^A-Za-z0-9._-]", "_", tf)
  
  export.bed(
    gr_tf,
    file.path("~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 2 (motifs-guides)/Script outputs/TCF3_motifs 0.01", paste0(tf_safe, "_motifs.bed"))
  )
}


# gRNAs -------------------------------------------------------

# Import gRNA designs from benchling excel sheet
benchling_gRNAs <- read_excel("../Input data/gRNA designs/KLF16 gRNA designs (benchling).xlsx")

# Filter for on/off target scores above 60
filtered_benchling_gRNAs <- benchling_gRNAs %>%
  filter(`Specificity score` > 60, `Efficiency score` > 60)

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

export(gRNA_gr, "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 2 (motifs-guides)/Script outputs/TCF3_all_gRNAs.bed")

gRNA_footprints60 <- resize(gRNA_gr, width = 60, fix = "center")
export(gRNA_footprints60, "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 2 (motifs-guides)/Script outputs/TCF3_gRNA_footprints60.bed")


# sgRNA hits-----------------------------------------

motif_gr_list <- lapply(motif_results, function(x) {
  if (is.null(x)) return(NULL)
  unlist(x)
})
motif_gr_list <- motif_gr_list[!sapply(motif_gr_list, is.null)]
motif_gr <- reduce(unlist(GRangesList(motif_gr_list)))



hits <- findOverlaps(motif_gr, gRNA_gr, ignore.strand = TRUE)

intersections <- pintersect(
  motif_gr[queryHits(hits)],
  gRNA_gr[subjectHits(hits)],
  ignore.strand = TRUE
)

# Remove duplicate intervals if necessary
intersections <- unique(intersections)

# Convert to BED coordinates (0-based start)
start(intersections) <- start(intersections) - 1

export(
  intersections,
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Figure 2 (motifs-guides)/Script outputs/KLF16_overlap.bed"
)


hits <- findOverlaps(motif_gr, gRNA_footprints60, ignore.strand = TRUE)

intersections <- pintersect(
  motif_gr[queryHits(hits)],
  gRNA_footprints60[subjectHits(hits)],
  ignore.strand = TRUE
)

# Remove duplicate intervals if necessary
intersections <- unique(intersections)
