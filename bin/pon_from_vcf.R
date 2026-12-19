#!/usr/bin/env Rscript

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Format short-read SV calls ready to annotate long-read SV calls
# (the panel-of-normals format read by vcf_pon_annotator.py / vcf_sr_annotator.py)
#
# Usage: pon_from_vcf.R <short_read.vcf[.gz]> <out.tsv.gz>
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

suppressPackageStartupMessages({
  library(VariantAnnotation)
  library(StructuralVariantAnnotation)
  library(GenomeInfoDb)
  library(data.table)
  library(stringr)
  library(tidyr)
  library(dplyr)
  library(purrr)
})

args <- commandArgs(trailingOnly = T)
if (length(args) != 2) {
  stop("Usage: pon_from_vcf.R <short_read.vcf[.gz]> <out.tsv.gz>")
}

# INSERTION:
# CHROM POS CHROM SVLEN CIPOS1 CIPOS2 SVTYPE CC

# BND:
# CHROM POS CHROM2 END CIPOS1 CIPOS2 SVTYPE CC

# EVERYTHING ELSE:
# CHROM POS CHROM END CIPOS1 CIPOS2 SVTYPE CC

breakpointgr2bedpeType <- function(gr){

  # confidence intervals (0 when the VCF has none)
  ci <- function(values) if (is.null(values)) rep(NA, length(gr)) else sapply(values, function(x) x[2])
  ci1 <- ci(gr$CIPOS)
  ci2 <- ci(gr$CIRPOS)

  bedpe <- data.frame(chrom1 = GenomeInfoDb::seqnames(gr),
                      start1 = start(gr) - 1,
                      end1 = end(gr),
                      chrom2 = GenomeInfoDb::seqnames(partner(gr)),
                      start2 = start(partner(gr)) - 1,
                      end2 = end(partner(gr)),
                      name = names(gr),
                      ci1 = ci1,
                      ci2 = ci2,
                      inslen = gr$insLen,
                      svtype = gr$simpleSVtype)

  bedpe <- bedpe[(as.character(bedpe$chrom1) < as.character(bedpe$chrom2)) |
                   (bedpe$chrom1 == bedpe$chrom2 & bedpe$start1 < bedpe$start2), ]

  return(bedpe)

}

vcf <- VariantAnnotation::readVcf(args[1], "hg38")
gr <- breakpointRanges(vcf, inferMissingBreakends = TRUE, info_columns = c("CIPOS", "CIRPOS", "SVLEN"))

if (length(gr) == 0) {
  # No short-read SVs: an empty file (nothing to annotate against)
  bed <- data.frame(chrom1 = character(), start1 = integer(), chrom2 = character(), start2 = integer(),
                    ci1 = integer(), ci2 = integer(), svtype = character(), cc = integer())
} else {
  svtype <- simpleEventType(gr)
  mcols(gr)$simpleSVtype <- svtype
  bed <- breakpointgr2bedpeType(gr)

  bed <- bed %>%
    dplyr::mutate(ci1 = ifelse(is.na(ci1), 0, ci1),
                  ci2 = ifelse(is.na(ci2), 0, ci2),
                  cc = 1) %>%
    dplyr::mutate(start2 = ifelse(svtype == "INS", inslen, start2)) %>%
    dplyr::select(chrom1, start1, chrom2, start2, ci1, ci2, svtype, cc)
}

fwrite(bed, args[2], sep = ",", quote = F, row.names = F, col.names = F)
