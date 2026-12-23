process SV_CONSENSUS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'oras://community.wave.seqera.io/library/bcftools_htslib_pysam_pandas_python:c7b79d088bc6fee6'
        : 'community.wave.seqera.io/library/bcftools_htslib_pysam_pandas_python:ea02b234f1a24a2e'}"

    input:
    tuple val(meta), path(bedpes)

    output:
    tuple val(meta), path("${prefix}.txt")  , emit: txt
    tuple val(meta), path("${prefix}.bedpe"), emit: bedpe
    tuple val("${task.process}"), val('pandas'), eval("python -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    when:
    task.ext.when == null || task.ext.when

    script:
    // Groups the callers' SVs that agree within the tolerances (args: --pos-tolerance,
    // --len-tolerance, --min-support; set in conf/modules.config). SUPPORT = number of callers.
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.consensus.somatic.svs"
    """
    sv_consensus_bedpe.py \\
        ${bedpes} \\
        ${args} \\
        --output ${prefix}.txt \\
        --bedpe-output ${prefix}.bedpe
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.consensus.somatic.svs"
    """
    printf "CHR1\\tPOS1\\tEND1\\tCHR2\\tPOS2\\tEND2\\tSVTYPE\\tLENGTH\\tSUPPORT\\tSOURCES\\tSV_IDS\\tSAMPLES\\tCALLERS\\tSTRANDS\\n" > ${prefix}.txt
    printf "#chrom1\\tstart1\\tend1\\tchrom2\\tstart2\\tend2\\tname\\tscore\\tstrand1\\tstrand2\\tsvtype\\tsupport\\tsources\\tsv_ids\\tsamples\\tcallers\\tstrands\\n" > ${prefix}.bedpe
    """
}
