suppressPackageStartupMessages(library(ggplot2))

dir.create("results", showWarnings = FALSE)
set.seed(42)

regions <- data.frame(
region_id = sprintf("REG_%03d", seq_len(60L)),
chrom = rep(c("chr1", "chr2", "chr7"), each = 20L),
start = sort(sample(1e6:5e6, 60L)),
stringsAsFactors = FALSE
)
regions$end <- regions$start + sample(2000:15000, 60L, replace = TRUE)
regions$width <- regions$end - regions$start + 1L

peaks <- data.frame(
peak_id = sprintf("PK_%03d", seq_len(40L)),
chrom = rep(c("chr1", "chr2", "chr7"), length.out = 40L),
start = sample(1e6:5e6, 40L),
stringsAsFactors = FALSE
)
peaks$end <- peaks$start + sample(1500:8000, 40L, replace = TRUE)

has_gr <- requireNamespace("GenomicRanges", quietly = TRUE)
if (has_gr) {
gr_reg <- GenomicRanges::GRanges(seqnames = regions$chrom, ranges = IRanges::IRanges(regions$start, regions$end))
gr_pk <- GenomicRanges::GRanges(seqnames = peaks$chrom, ranges = IRanges::IRanges(peaks$start, peaks$end))
regions$overlap_count <- GenomicRanges::countOverlaps(gr_reg, gr_pk)
} else {
regions$overlap_count <- vapply(seq_len(nrow(regions)), function(i) {
sum(peaks$chrom == regions$chrom[i] & peaks$start <= regions$end[i] & peaks$end >= regions$start[i])
}, integer(1))
}

write.csv(regions, "results/genomic_interval_overlaps.csv", row.names = FALSE)

p <- ggplot(regions, aes(x = chrom, y = log10(width), fill = chrom)) +
geom_boxplot(show.legend = FALSE, alpha = 0.8) +
labs(
title = "Genomic Interval Width Distribution by Chromosome",
subtitle = sprintf("GenomicRanges active: %s | Total intervals: %d", has_gr, nrow(regions)),
x = "Chromosome",
y = "log10(Interval Width in bp)"
) +
theme_minimal(base_size = 11)

ggsave("results/genomic_interval_widths.png", plot = p, width = 7.5, height = 4.6, dpi = 300)
