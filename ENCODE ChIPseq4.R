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

# Filter for peaks in the TCF3 promoter
tcf3_prom <- GRanges(
  seqnames = "chr19",
  ranges   = IRanges(
    start = 1652500L,
    end   = 1653800L
  ),
  strand   = "-"            
)

gr_tcf3_merged_list <- lapply(gr_list, function(gr) {
  hits   <- findOverlaps(gr, tcf3_prom)
  gr_hit <- gr[queryHits(hits)]
  GenomicRanges::reduce(gr_hit)
})

# Export all peaks as one merged BED
all_peaks_gr <- unlist(GRangesList(gr_tcf3_merged_list))
export.bed(all_peaks_gr, "../Results/tcf3_merged_peaks.bed")

# Export each filtered peaks as an individual bed file for each TF
outdir <- "../Results/TCF3prom_filtered_bed_files"
dir.create(outdir)
for (fn in names(gr_tcf3_merged_list)) {
  gr  <- gr_tcf3_merged_list[[fn]]
  path <- file.path(outdir, paste0(fn, ".bed"))
  export(gr, con = path, format = "BED")
}


# Make a tcf3_tibble with gr_list and added details from ENCODE metadata
metadata <- readRDS("../Input Data/Encode TF ChIP-seq/metadata_tibble")

tcf3_tibble <- tibble(filename = names(gr_tcf3_merged_list)) %>%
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
    gr_df = list(as.data.frame(gr_tcf3_merged_list[[filename]]))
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
tcf3_tibble <- tcf3_tibble %>%
  rowwise() %>% 
  mutate(
    sequence = as.character(
      getSeq(Hsapiens, seqnames, start, end)
    )
  ) %>%
  ungroup()


# Put ChIP-seq sequences together named by TF, file and experiment accession
chipseq_seqs <- DNAStringSet(tcf3_tibble$sequence)
headers <- paste(tcf3_tibble$`Transcription factor`)
names(chipseq_seqs) <- headers

writeXStringSet(chipseq_seqs, "../Input Data/Encode TF ChIP-seq/chipseq_seqs.fa")


# Find motifs using JASPAR
chipseq_tfs <- unique(tcf3_tibble$`Transcription factor`)

opts <- list(
  collection = "CORE",
  tax_group  = "vertebrates",
  name       = chipseq_tfs
)

pfm_list <- getMatrixSet(JASPAR2020, opts = opts)
pwm_list <- toPWM(pfm_list)

hits <- searchSeq(
  x         = pwm_list,
  subject   = chipseq_seqs,
  seqname   = names(chipseq_seqs),
  min.score = "90%",
  strand    = "*"
)

hits_df <- do.call(rbind, lapply(hits, as.data.frame)) %>%
  mutate(length = end - start + 1) %>%
  select(seqnames, ID, TF, start, end, strand, siteSeqs)
write_xlsx(hits_df, "../Results/TFmotif_hits.xlsx")

# Make motif sequences into a fasta file
motif_seqs <- DNAStringSet(hits_df$siteSeqs)
names(motif_seqs) <- paste0(
  hits_df$TF, "_",
  hits_df$seqnames, "_",
  hits_df$strand
)
writeXStringSet(motif_seqs, "../Results/motif_sequences.fasta")

# Make motifs into gRanges
motif_gr <- matchMotifs(
  pwms   = pwm_list,
  subject = tcf3_prom,
  genome = BSgenome.Hsapiens.UCSC.hg38,
  out    = "positions",
  p.cutoff = 0.0005
)

# Make motif gRanges into a df and add TF names
motif_names <- names(motif_gr)
motif_df <- do.call(rbind, lapply(seq_along(motif_gr), function(i) {
  gr <- motif_gr[[i]]
  if (length(gr) == 0) return(NULL)
  df <- as.data.frame(gr)
  df$motif <- motif_names[i]
  df
}))

motif_tf_map <- tibble(
  motif = names(pfm_list),
  TF_name = sapply(pfm_list, function(x) x@name)
)
motif_df <- motif_df %>%
  left_join(motif_tf_map, by = "motif")


# Make a bed file with motifs for each TF
dir.create("../Results/motif_bed_files")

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
    file.path("../Results/motif_bed_files", paste0("TF_", tf_safe, "_motifs.bed"))
  )
}

# Make a bed file with all TFs in one
all_motif_gr <- unlist(motif_gr)
export.bed(all_motif_gr, "../Results/tcf3_motifs.bed")


# Find overlaps between gRNAs and motifs
gRNA_gr <- readRDS("../Input data/gRNA designs/gRNA_gr_TCF3.rds")
overlaps <- findOverlaps(gRNA_gr, motif_gr)
overlapping_gRNAs <- gRNA_gr[queryHits(overlaps)]

overlaps_df <- data.frame(
  gRNA_index = queryHits(overlaps),
  motif_index = subjectHits(overlaps)
)
overlap_ranges <- pintersect(
  gRNA_gr[queryHits(overlaps)],
  motif_gr[subjectHits(overlaps)]
)

overlap_ranges_clean <- overlap_ranges[width(overlap_ranges) > 0]
strand(overlap_ranges_clean) <- "*"
seqlevelsStyle(overlap_ranges_clean) <- "UCSC"

# Bed file
export(overlap_ranges_clean, "../Results/overlaps.bed", format = "BED")