process SR_PON {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'oras://community.wave.seqera.io/library/bioconductor-structuralvariantannotation_bioconductor-variantannotation_r-data.table_r-dplyr_pruned:04e28a941e1e4eb8'
        : 'community.wave.seqera.io/library/bioconductor-structuralvariantannotation_bioconductor-variantannotation_r-data.table_r-dplyr_pruned:5aa23caaeec591e3'}"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("${prefix}.tsv.gz"), emit: pon
    tuple val("${task.process}"), val('structuralvariantannotation'), eval("Rscript -e 'cat(as.character(packageVersion(\"StructuralVariantAnnotation\")))'"), topic: versions, emit: versions_sva

    when:
    task.ext.when == null || task.ext.when

    script:
    // The sample's short-read germline SV calls, in the panel-of-normals format that
    // vcf_sr_annotator.py reads (used to remove germline SVs from tumour-only calls)
    prefix = task.ext.prefix ?: "${meta.id}.short_read_germline"
    """
    # uncompressed copy: R reads bgzipped VCFs only, and the input may be plain gzip. Done in R
    # because the Singularity image has no gzip; gzfile() also reads uncompressed files.
    Rscript -e 'a <- commandArgs(TRUE); con <- gzfile(a[1]); writeLines(readLines(con), a[2]); close(con)' \
        ${vcf} short_read_germline.vcf
    pon_from_vcf.R short_read_germline.vcf ${prefix}.tsv.gz
    rm short_read_germline.vcf
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.short_read_germline"
    """
    touch ${prefix}.tsv.gz
    """
}
