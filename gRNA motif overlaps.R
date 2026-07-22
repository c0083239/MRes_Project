# Overlap guides and motifs
install.packages("BiocManager")
BiocManager::install(c("GenomicRanges", "rtracklayer"))
library(GenomicRanges)
library(rtracklayer)

KLF16_motifs <- readRDS("../Results/motif_results_KLF16_region.rds")
KLF16_gRNAs <- readRDS("../Input data/gRNA designs/gRNA_gr_KLF16.rds")

motif_gr_list <- lapply(motif_results, function(x) {
  if (is.null(x)) return(NULL)
  unlist(x)
})
motif_gr_list <- motif_gr_list[!sapply(motif_gr_list, is.null)]
motif_gr <- reduce(unlist(GRangesList(motif_gr_list)))



hits <- findOverlaps(motif_gr, KLF16_gRNAs, ignore.strand = TRUE)
overlap <- motif_gr[queryHits(hits)]

KLF16_overlap_bed <- overlap
start(KLF16_overlap_bed) <- start(KLF16_overlap_bed) - 1

export(KLF16_overlap_bed, "../Results/gRNA_motif_overlaps/KLF16_overlap.bed")


