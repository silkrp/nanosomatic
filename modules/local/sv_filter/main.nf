process SV_FILTER {
    tag "${meta.id}:${caller}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'oras://community.wave.seqera.io/library/bcftools_htslib_pysam_pandas_python:8290de3397ff1e23'
        : 'community.wave.seqera.io/library/bcftools_htslib_pysam_pandas_python:ea9a878ee10acc19'}"

    input:
    tuple val(meta), val(caller), val(somatic_filter), path(vcf, stageAs: 'input/*'), path(sr_pon)
    path pon

    output:
    tuple val(meta), val(caller), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.tbi"), emit: vcf
    tuple val("${task.process}"), val('bcftools'), eval("bcftools --version | sed '1!d;s/^bcftools //'"), topic: versions, emit: versions_bcftools
    tuple val("${task.process}"), val('pysam'), eval("python -c 'import pysam; print(pysam.__version__)'"), topic: versions, emit: versions_pysam

    when:
    task.ext.when == null || task.ext.when

    script:
    // Keeps the caller's PASS calls. With somatic_filter (long-read calls of tumour-only samples)
    // the calls are also annotated and filtered as somatic:
    //  - pon:    SVs in a panel of normals          -> INFO/MUT_TYPE=germline, removed
    //  - sr_pon: SVs in the sample's short-read germline calls -> INFO/SR_CALLS=true, removed
    // Matched samples are used as called (the caller has already compared against the normal),
    // as are the short-read somatic calls.
    prefix = task.ext.prefix ?: "${meta.id}.${caller}.somatic"
    def annotate_pon = somatic_filter && pon
    def annotate_sr  = somatic_filter && sr_pon
    def filters = []
    if (annotate_pon) filters << 'INFO/MUT_TYPE="somatic"'
    if (annotate_sr)  filters << 'INFO/SR_CALLS="false"'
    // one command per line: a failure in an '&&' list would not stop the script (set -e)
    def pon_cmd    = annotate_pon ? "vcf_pon_annotator.py \$current ${pon} pon_annotated.vcf\n    current=pon_annotated.vcf" : ''
    def sr_cmd     = annotate_sr  ? "vcf_sr_annotator.py \$current ${sr_pon} sr_annotated.vcf\n    current=sr_annotated.vcf" : ''
    def filter_arg = filters ? "-i '${filters.join(' && ')}'" : ''
    """
    set -o pipefail

    # PASS calls only
    bcftools view -f PASS ${vcf} -o pass.vcf

    # SAVANA VCFs use INFO/END without declaring it in the header, which breaks bcftools sort
    if ! grep -q '^##INFO=<ID=END,' <(bcftools view -h pass.vcf); then
        echo '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">' > end_header.txt
        bcftools annotate --header-lines end_header.txt pass.vcf -o pass.header.vcf
        mv pass.header.vcf pass.vcf
    fi

    current=pass.vcf
    ${pon_cmd}
    ${sr_cmd}

    # the annotators remove INFO/END from each record: declare it again so the header stays valid
    if ! grep -q '^##INFO=<ID=END,' <(bcftools view -h \$current); then
        echo '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">' > end_header.txt
        bcftools annotate --header-lines end_header.txt \$current -o reheadered.vcf
        current=reheadered.vcf
    fi

    bcftools view ${filter_arg} \$current \\
        | bcftools sort -Oz -o ${prefix}.vcf.gz --write-index=tbi
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.${caller}.somatic"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
