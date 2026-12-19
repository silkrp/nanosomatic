process VCF_TO_BEDPE {
    tag "${meta.id}:${caller}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'oras://community.wave.seqera.io/library/bioconductor-structuralvariantannotation_bioconductor-variantannotation_r-data.table_r-dplyr_pruned:04e28a941e1e4eb8'
        : 'community.wave.seqera.io/library/bioconductor-structuralvariantannotation_bioconductor-variantannotation_r-data.table_r-dplyr_pruned:5aa23caaeec591e3'}"

    input:
    tuple val(meta), val(caller), path(vcf), path(tbi)

    output:
    tuple val(meta), val(caller), path("${prefix}.bedpe"), emit: bedpe
    tuple val("${task.process}"), val('structuralvariantannotation'), eval("Rscript -e 'cat(as.character(packageVersion(\"StructuralVariantAnnotation\")))'"), topic: versions, emit: versions_sva

    when:
    task.ext.when == null || task.ext.when

    script:
    // One row per SV (both breakends), with the caller name in the 'caller' column
    prefix = task.ext.prefix ?: "${meta.id}.${caller}.somatic"
    """
    convert_vcf_to_bedpe.R ${vcf} ${meta.id} ${caller.toUpperCase()} ${prefix}.bedpe
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.${caller}.somatic"
    """
    printf "chrom1\\tstart1\\tend1\\tchrom2\\tstart2\\tend2\\tname\\tscore\\tstrand1\\tstrand2\\tsvtype\\tid\\tsample\\tcaller\\n" > ${prefix}.bedpe
    """
}
