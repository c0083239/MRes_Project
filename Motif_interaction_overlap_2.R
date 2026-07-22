library(GenomicRanges)
library(rtracklayer)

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
  "~/Library/CloudStorage/OneDrive-NewcastleUniversity/Lisa Russell's files - Lucy Noursadeghi/Dry lab/N_Brittain_Enhancer_data_upload_200426/Interaction data/HiP-HoP predictions/TCF3_PBX1/hg38_info_pval-0.05_PreB697_TCF3.bed.bedpe"
)


# convert each file to GRanges
gr_list <- lapply(interaction_files, function(f) {
  
  x <- read.table(f)
  
  GRanges(
    seqnames = x$V4,
    ranges = IRanges(
      start = x$V5 + 1,
      end = x$V6
    )
  )
})

# merge overlapping regions
interactions <- Reduce(intersect, gr_list)

gr_bed <- interactions
start(gr_bed) <- start(gr_bed) - 1

export(gr_bed, "../Results/interactions.bed")



# Find overlaps between motifs and overlapped interactions
motif_results <- readRDS("../Results/motif_results_KLF16_region.rds")

motif_gr_list <- lapply(motif_results, function(x) {
  if (is.null(x)) return(NULL)
  unlist(x)
})
motif_gr_list <- motif_gr_list[!sapply(motif_gr_list, is.null)]
motif_gr <- reduce(unlist(GRangesList(motif_gr_list)))

hits <- findOverlaps(motif_gr, interactions, ignore.strand = TRUE)
motif_overlap <- motif_gr[queryHits(hits)]

motif_bed <- motif_overlap
start(motif_bed) <- start(motif_bed) - 1

export(motif_bed, "../Results/motif_overlap.bed")

