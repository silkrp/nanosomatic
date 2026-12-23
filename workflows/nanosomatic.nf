/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { SAMTOOLS_FAIDX         } from '../modules/nf-core/samtools/faidx/main'
include { SV_CALLING             } from '../subworkflows/local/sv_calling/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_nanosomatic_pipeline'
include { svCallers              } from '../subworkflows/local/utils_nfcore_nanosomatic_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NANOSOMATIC {

    take:
    ch_samplesheet // channel: [ meta, tumour_bam, tumour_bai, normal_bam, normal_bai, phased_vcf, sr_somatic_vcf, sr_germline_vcf ]
    fasta          // string: reference FASTA
    fasta_fai      // string: optional FASTA index (default: <fasta>.fai, made with samtools faidx if missing)
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    //
    // Reference FASTA and its index
    //
    // nanomonsv and Severus look for the index next to the FASTA, so it must be named <fasta>.fai
    def ch_fasta_file = [[id: file(fasta).simpleName], file(fasta, checkIfExists: true)]
    def fai = fasta_fai ? file(fasta_fai, checkIfExists: true) : file("${fasta}.fai")
    if (fasta_fai && fai.name != "${file(fasta).name}.fai") {
        error("--fasta_fai must be named after the FASTA (${file(fasta).name}.fai), not ${fai.name}.")
    }
    def ch_fasta
    if (fai.exists()) {
        ch_fasta = channel.value(ch_fasta_file + [fai])
    } else {
        SAMTOOLS_FAIDX(channel.value(ch_fasta_file + [[]]), false)
        ch_fasta = SAMTOOLS_FAIDX.out.fai.map { _meta, index -> ch_fasta_file + [index] }.first()
    }

    //
    // SUBWORKFLOW: Somatic SVs (nanomonsv, SAVANA, Severus) and their consensus
    //
    SV_CALLING(ch_samplesheet, ch_fasta, svCallers())

    //
    // Consensus calls of all samples in one file (header kept once), in sample order
    //
    SV_CALLING.out.consensus_txt
        .map { _meta, txt -> txt }
        .collectFile(name: 'cohort.consensus.somatic.svs.txt', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: "${outdir}/svs/consensus")
    SV_CALLING.out.consensus_bedpe
        .map { _meta, bedpe -> bedpe }
        .collectFile(name: 'cohort.consensus.somatic.svs.bedpe', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: "${outdir}/svs/consensus")
    SV_CALLING.out.consensus_sr_txt
        .map { _meta, txt -> txt }
        .collectFile(name: 'cohort.consensus_with_sr.somatic.svs.txt', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: "${outdir}/svs/consensus_with_sr")
    SV_CALLING.out.consensus_sr_bedpe
        .map { _meta, bedpe -> bedpe }
        .collectFile(name: 'cohort.consensus_with_sr.somatic.svs.bedpe', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: "${outdir}/svs/consensus_with_sr")

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'nanosomatic_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'nanosomatic'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
