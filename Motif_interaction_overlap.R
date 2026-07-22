# TF motif and HipHop interaction overlap
library(GenomicRanges)
library(rtracklayer)
library(stringr)

# ----- user inputs -----
motif_files <- c(
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/BACH1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/BHLHE40_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/CTCF_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/EBF1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/EGR1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/ELF1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/ELK1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/ETS1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/HSF1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/IKZF1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/MAX_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/MAZ_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/MEF2B_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/MXI1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/MYC_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/NFATC3_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/NR2F1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/NRF1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/PKNOX1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/RELA_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/RELB_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/RFX5_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/RUNX3_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/SP1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/SPI1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/STAT1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/TBP_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/TCF3_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/USF1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/USF2_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/YY1_motifs.bed",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/Results/KLF16_motif_bed_files/ZEB1_motifs.bed"
)

interaction_files <- c(
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/N_Brittain_Enhancer_data_upload_200426/Interaction data/HiP-HoP predictions/TCF3_HLF/hg38_info_fval-0.05_L707D_TCF3.bed.bedpe",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/N_Brittain_Enhancer_data_upload_200426/Interaction data/HiP-HoP predictions/TCF3_HLF/hg38_info_pval-0.05_L707D_TCF3.bed.bedpe",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/N_Brittain_Enhancer_data_upload_200426/Interaction data/HiP-HoP predictions/TCF3_PBX1/hg38_info_fval-0.05_PreB697_TCF3.bed.bedpe",
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/N_Brittain_Enhancer_data_upload_200426/Interaction data/HiP-HoP predictions/TCF3_PBX1/hg38_info_pval-0.05_PreB697_TCF3.bed.bedpe"
)

out_summary <- "../Results/Motif_analysis/overlap_summary.csv"
out_details <- "../Results/Motif_analysis/overlap_details.csv"
bed_out_dir <- "../Results/Motif_analysis/split_beds"

# ----- Helpers -----
read_bed_list <- function(files) {
  lapply(setNames(files, basename(files)), function(f) {
    x <- import(f)
    mcols(x)$source_file <- basename(f)
    x
  })
}

read_bedpe_as_grange <- function(f) {
  df <- read.table(f, header = FALSE, sep = "\t", comment.char = "")
  gr <- GRanges(seqnames = df$V4, ranges = IRanges(start = df$V5, end = df$V6), id = df$V7)
  mcols(gr)$source_file <- basename(f)
  gr
}

# ----- Load data -----
interaction_list <- lapply(setNames(interaction_files, basename(interaction_files)), read_bedpe_as_grange)
motif_list <- read_bed_list(motif_files)

if (!dir.exists(bed_out_dir)) dir.create(bed_out_dir, recursive = TRUE)

# ----- Loop and overlap -----
summary_list <- list()
detail_list  <- list()

for (int_name in names(interaction_list)) {
  for (motif_name in names(motif_list)) {
    int_gr   <- interaction_list[[int_name]]
    motif_gr <- motif_list[[motif_name]]
    
    hits <- findOverlaps(int_gr, motif_gr)
    
    summary_list[[length(summary_list) + 1]] <- data.frame(
      interaction_file = int_name, motif_file = motif_name,
      n_int = length(int_gr), n_motif = length(motif_gr),
      n_overlaps = length(hits)
    )
    
    if (length(hits) > 0) {
      q_gr <- int_gr[queryHits(hits)]
      s_gr <- motif_gr[subjectHits(hits)]
      ov   <- pintersect(q_gr, s_gr)
      
      # Save detailed overlap data
      detail_list[[paste(int_name, motif_name, sep = "__")]] <- data.frame(
        interaction_file = int_name, motif_file = motif_name,
        interaction_chr = as.character(seqnames(q_gr)),
        interaction_start = start(q_gr), interaction_end = end(q_gr),
        motif_chr = as.character(seqnames(s_gr)),
        motif_start = start(s_gr), motif_end = end(s_gr),
        overlap_chr = as.character(seqnames(ov)),
        overlap_start = start(ov), overlap_end = end(ov), overlap_width = width(ov)
      )
      
      # Export individual overlap BED file with clean naming
      # Extract only the specific ID (L707D or PreB697)
      int_id <- str_extract(int_name, "L707D|PreB697")
      # Extract motif name (remove extension)
      mot_id <- sub("\\.bed$", "", motif_name)
      
      # Define filename
      out_f <- file.path(bed_out_dir, paste0(int_id, "_", mot_id, ".bed"))
      
      # Export to disk
      export(ov, out_f, format = "bed")
    }
  }
}

# ----- Save summary -----
write.csv(do.call(rbind, summary_list), out_summary, row.names = FALSE)
if (length(detail_list) > 0) write.csv(do.call(rbind, detail_list), out_details, row.names = FALSE)
