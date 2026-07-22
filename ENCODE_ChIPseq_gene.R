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
    start = 1652500L,
    end   = 1653800L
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

# Export each filtered peaks as an individual bed file for each TF
outdir <- "../Results/KLF16_filtered_bed_files"
dir.create(outdir)
for (fn in names(gr_gene_merged_list)) {
  gr  <- gr_gene_merged_list[[fn]]
  path <- file.path(outdir, paste0(fn, ".bed"))
  export(gr, con = path, format = "BED")
}

# Export all peaks as one merged BED
all_peaks_gr <- unlist(GRangesList(gr_gene_merged_list))
export.bed(all_peaks_gr, "../Results/KLF16_merged_peaks.bed")

# Make a gene_tibble with gr_list and added details from ENCODE metadata
metadata <- readRDS("../Input Data/Encode TF ChIP-seq/metadata_tibble")

methods_chipseq_table <- tibble(filename = names(gr_list)) %>%
  left_join(
    metadata %>% 
      select(`File accession`,
             `Experiment accession`,
             `Experiment target`,
             `Biosample term name`),
    by = c("filename" = "File accession"))
write_xlsx(methods_chipseq_table, "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Write up/Methods figure/chipseq_table.xlsx")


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
dir.create("../Results/KLF16_motif_bed_files")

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
    file.path("../Results/KLF16_motif_bed_files", paste0(tf_safe, "_motifs.bed"))
  )
}


