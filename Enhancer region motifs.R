# Identifying TF motifs in enhancer regions
library(Biostrings)
library(TFBSTools)
library(JASPAR2020)
library(BSgenome.Hsapiens.UCSC.hg38)


# Inputs for each region (KLF16)
chr <- "chr19"
region_start <- 1840000
region_end <- 1870000
strand <- "*"
min_score <- "90%"
outdir <- "../Results/bed_out"
tf_list <- c("SPI1", "EZH2", "IRF4", "EBF1", "TCF3", "POU2F2", "PAX5", "IKZF1", "RUNX3", "BCL11A", "ARID3A")

dir.create(outdir)

# Get sequence
genome <- BSgenome.Hsapiens.UCSC.hg38
subject <- getSeq(genome, names = chr, start = region_start, end = region_end)

# Get JASPAR human motifs
opts <- list(
  tax_group = "vertebrates",
  species = 9606,
  name = tf_list
)
pfm_list <- getMatrixSet(JASPAR2020, opts)

# Convert PFMs to PWMs
pwm_list <- toPWM(pfm_list, pseudocounts = 0.8)

# Scan and export
for (i in seq_along(pwm_list)) {
  pwm <- pwm_list[[i]]
  tf_name <- name(pfm_list[[i]])
  tf_name <- gsub("[^A-Za-z0-9._-]", "_", tf_name)

  
  hits <- searchSeq(
    x = pwm,
    subject = subject,
    seqname = paste0(chr, ":", region_start, "-", region_end),
    min.score = min_score,
    strand = strand
  )
  
  if (length(hits) == 0) next
  
  hits_df <- as.data.frame(hits)
  
  bed <- data.frame(
    chrom = chr,
    start = region_start + hits_df$start - 2,
    end = region_start + hits_df$end - 1,
    name = tf_name,
    score = if ("score" %in% names(hits_df)) hits_df$score else 0,
    strand = if ("strand" %in% names(hits_df)) as.character(hits_df$strand) else "+"
  )
  
  write.table(
    bed,
    file = file.path(outdir, paste0(tf_name, ".bed")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}




# ---------------------------------------------------------
# Inputs for each region (whole region- diss)
chr <- "chr19"
region_start <- 1600000
region_end <- 3160000
strand <- "*"
min_score <- "90%"
outdir <- "../Results/bed_out_whole"
tf_list <- c("SPI1", "EZH2", "IRF4", "EBF1", "TCF3", "POU2F2", "PAX5", "IKZF1", "RUNX3", "BCL11A", "ARID3A")

dir.create(outdir)

# Get sequence
genome <- BSgenome.Hsapiens.UCSC.hg38
subject <- getSeq(genome, names = chr, start = region_start, end = region_end)

# Get JASPAR human motifs
opts <- list(
  tax_group = "vertebrates",
  species = 9606,
  name = tf_list
)
pfm_list <- getMatrixSet(JASPAR2020, opts)

# Convert PFMs to PWMs
pwm_list <- toPWM(pfm_list, pseudocounts = 0.8)

# Scan and export
for (i in seq_along(pwm_list)) {
  pwm <- pwm_list[[i]]
  tf_name <- name(pfm_list[[i]])
  tf_name <- gsub("[^A-Za-z0-9._-]", "_", tf_name)
  
  
  hits <- searchSeq(
    x = pwm,
    subject = subject,
    seqname = paste0(chr, ":", region_start, "-", region_end),
    min.score = min_score,
    strand = strand
  )
  
  if (length(hits) == 0) next
  
  hits_df <- as.data.frame(hits)
  
  bed <- data.frame(
    chrom = chr,
    start = region_start + hits_df$start - 2,
    end = region_start + hits_df$end - 1,
    name = tf_name,
    score = if ("score" %in% names(hits_df)) hits_df$score else 0,
    strand = if ("strand" %in% names(hits_df)) as.character(hits_df$strand) else "+"
  )
  
  write.table(
    bed,
    file = file.path(outdir, paste0(tf_name, ".bed")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}


# ---------------------------------------------------------
# Inputs for each region (whole region- literature)
chr <- "chr19"
region_start <- 1600000
region_end <- 3160000
strand <- "*"
min_score <- "90%"
outdir <- "../Results/bed_out_whole_lit"
tf_list <- c("IRF4", "EBF1", "TCF3", "PAX5", "IKZF1", "IRF8", "SPI1", "MYB", "Gfi1", "ZBTB17", "RUNX1", "FOXO1", "BCL6", "BACH2", "LEF1", "IKZF3")

dir.create(outdir)

# Get sequence
genome <- BSgenome.Hsapiens.UCSC.hg38
subject <- getSeq(genome, names = chr, start = region_start, end = region_end)

# Get JASPAR human motifs
opts <- list(
  tax_group = "vertebrates",
  species = 9606,
  name = tf_list
)
pfm_list <- getMatrixSet(JASPAR2020, opts)

# Convert PFMs to PWMs
pwm_list <- toPWM(pfm_list, pseudocounts = 0.8)

# Scan and export
for (i in seq_along(pwm_list)) {
  pwm <- pwm_list[[i]]
  tf_name <- name(pfm_list[[i]])
  tf_name <- gsub("[^A-Za-z0-9._-]", "_", tf_name)
  
  
  hits <- searchSeq(
    x = pwm,
    subject = subject,
    seqname = paste0(chr, ":", region_start, "-", region_end),
    min.score = min_score,
    strand = strand
  )
  
  if (length(hits) == 0) next
  
  hits_df <- as.data.frame(hits)
  
  bed <- data.frame(
    chrom = chr,
    start = region_start + hits_df$start - 2,
    end = region_start + hits_df$end - 1,
    name = tf_name,
    score = if ("score" %in% names(hits_df)) hits_df$score else 0,
    strand = if ("strand" %in% names(hits_df)) as.character(hits_df$strand) else "+"
  )
  
  write.table(
    bed,
    file = file.path(outdir, paste0(tf_name, ".bed")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}


# ---------------------------------------------------------
# Inputs for each region (whole region- both)
chr <- "chr19"
region_start <- 1600000
region_end <- 3160000
strand <- "*"
min_score <- "90%"
outdir <- "../Results/bed_out_whole_both"
tf_list <- c("IRF4", "EBF1", "TCF3", "PAX5", "IKZF1", "IRF8", "SPI1", "MYB", "Gfi1", "ZBTB17", "RUNX1", "FOXO1", "BCL6", "BACH2", "LEF1", "IKZF3", "EZH2", "POU2F2", "RUNX3", "BCL11A", "ARID3A")

dir.create(outdir)

# Get sequence
genome <- BSgenome.Hsapiens.UCSC.hg38
subject <- getSeq(genome, names = chr, start = region_start, end = region_end)

# Get JASPAR human motifs
opts <- list(
  tax_group = "vertebrates",
  species = 9606,
  name = tf_list
)
pfm_list <- getMatrixSet(JASPAR2020, opts)

# Convert PFMs to PWMs
pwm_list <- toPWM(pfm_list, pseudocounts = 0.8)

# Scan and export
for (i in seq_along(pwm_list)) {
  pwm <- pwm_list[[i]]
  tf_name <- name(pfm_list[[i]])
  tf_name <- gsub("[^A-Za-z0-9._-]", "_", tf_name)
  
  
  hits <- searchSeq(
    x = pwm,
    subject = subject,
    seqname = paste0(chr, ":", region_start, "-", region_end),
    min.score = min_score,
    strand = strand
  )
  
  if (length(hits) == 0) next
  
  hits_df <- as.data.frame(hits)
  
  bed <- data.frame(
    chrom = chr,
    start = region_start + hits_df$start - 2,
    end = region_start + hits_df$end - 1,
    name = tf_name,
    score = if ("score" %in% names(hits_df)) hits_df$score else 0,
    strand = if ("strand" %in% names(hits_df)) as.character(hits_df$strand) else "+"
  )
  
  write.table(
    bed,
    file = file.path(outdir, paste0(tf_name, ".bed")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}

