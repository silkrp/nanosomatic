#!/usr/bin/env Rscript

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Convert an SV VCF into a paired-end BED (BEDPE) file
#
# Usage: convert_vcf_to_bedpe.R <in.vcf[.gz]> <sample> <caller> <out.bedpe>
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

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

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: convert_vcf_to_bedpe.R <in.vcf[.gz]> <sample> <caller> <out.bedpe>")
}

columns <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2", "name", "score",
             "strand1", "strand2", "svtype", "id", "sample", "caller")

breakpointgr2bedpeType <- function(gr){

  bedpe <- data.frame(chrom1 = GenomeInfoDb::seqnames(gr),
                      start1 = start(gr) - 1,
                      end1 = end(gr),
                      chrom2 = GenomeInfoDb::seqnames(partner(gr)),
                      start2 = start(partner(gr)) - 1,
                      end2 = end(partner(gr)),
                      name = names(gr),
                      partner.name = names(partner(gr)),
                      score = gr$QUAL, strand1 = strand(gr),
                      strand2 = strand(partner(gr)),
                      svtype = gr$simpleSVtype,
                      id = gr$sourceId)

  bedpe <- bedpe[(as.character(bedpe$chrom1) < as.character(bedpe$chrom2)) | (bedpe$chrom1 == bedpe$chrom2 & bedpe$start1 < bedpe$start2), -c(8)]
  return(bedpe)

}

vcf <- VariantAnnotation::readVcf(args[1], "hg38")

gr <- breakpointRanges(vcf, inferMissingBreakends = TRUE)

if (length(gr) == 0) {
  # No SVs (e.g. a caller found no somatic SVs): write the header only
  bedpe <- setNames(data.frame(matrix(ncol = length(columns), nrow = 0)), columns)
} else {
  svtype <- simpleEventType(gr)
  mcols(gr)$simpleSVtype <- svtype
  bedpe <- breakpointgr2bedpeType(gr)
  bedpe$sample <- args[2]
  bedpe$caller <- args[3]
}

fwrite(bedpe, args[4], sep = "\t", quote = F, row.names = F)
