//
// Subworkflow with functionality specific to the silkrp/nanosomatic pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //

    // One row per tumour sample. A sample with a normal BAM is run as matched (meta.matched),
    // one without as tumour-only. Missing BAM indexes default to <bam>.bai.
    channel
        .fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
        .map { row -> validateInputSamplesheet(row) }
        .set { ch_samplesheet }

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    genomeExistsError()
    // main.nf fills params.fasta from --genome after this file is included, and included files
    // keep their own copy of params, so look the --genome value up here too.
    def fasta = params.containsKey('fasta') ? params.fasta : getGenomeAttribute('fasta')
    if (!fasta) {
        error("A reference genome is required: use --fasta <genome.fa> or --genome <igenomes key>.")
    }
    def callers = svCallers()
    def unknown = callers - ['nanomonsv', 'savana', 'severus']
    if (unknown) {
        error("Unknown --sv_callers: ${unknown.join(', ')}. Choose from nanomonsv, savana, severus.")
    }
    if (!callers) {
        error("--sv_callers is empty: choose one or more of nanomonsv, savana, severus.")
    }
    if (callers.size() == 1) {
        log.warn("Only one SV caller (--sv_callers ${callers[0]}): no consensus call set is made without short-read calls.")
    }
    if (params.unmatched_normal_nanomonsv && !params.unmatched_normal_bam) {
        error("--unmatched_normal_nanomonsv needs --unmatched_normal_bam (nanomonsv reads the control BAM as well as its parsed files).")
    }
    if (params.simple_repeat_bed && !params.simple_repeat_bed.toString().endsWith('.gz')) {
        error("--simple_repeat_bed must be bgzipped and tabix-indexed (.bed.gz with .bed.gz.tbi).")
    }
}

//
// List of the SV callers to run (--sv_callers)
//
def svCallers() {
    return params.sv_callers.toString().tokenize(',')*.trim()*.toLowerCase().unique()
}

//
// A BAM's index: the samplesheet's, or <bam>.bai
//
def bamIndex(meta, bam, bai, label) {
    if (bai) {
        return bai
    }
    def default_bai = file("${bam}.bai")
    if (!default_bai.exists()) {
        error("Sample ${meta.id}: no ${label} BAM index. Add a ${label}_bai column, or create ${default_bai}.")
    }
    return default_bai
}

//
// Validate one samplesheet row; fill in default BAM indexes, meta.matched and, for
// tumour-only samples, the unmatched normal for nanomonsv (meta.unmatched_normal: [bam, bai,
// parse prefix or null], as path strings; null if there is none)
//
def validateInputSamplesheet(row) {
    def (meta, tumour_bam, tumour_bai, normal_bam, normal_bai, phased_vcf, sr_somatic_vcf, sr_germline_vcf, unmatched_bam, unmatched_parse) = row

    tumour_bai = bamIndex(meta, tumour_bam, tumour_bai, 'tumour')
    if (normal_bam) {
        normal_bai = bamIndex(meta, normal_bam, normal_bai, 'normal')
        // The callers stage both BAMs in one folder
        if (tumour_bam.name == normal_bam.name) {
            error("Sample ${meta.id}: the tumour and normal BAMs have the same file name (${tumour_bam.name}); rename one of them.")
        }
    }

    // The samplesheet's unmatched normal, or else --unmatched_normal_bam (with its index and parse)
    def unmatched = null
    if (normal_bam) {
        if (unmatched_bam) {
            log.warn("Sample ${meta.id} has a normal_bam, so its unmatched_normal_bam is not used.")
        }
    } else if (unmatched_bam) {
        unmatched = [
            unmatched_bam.toAbsolutePath().normalize().toString(),
            bamIndex(meta, unmatched_bam, null, 'unmatched normal').toAbsolutePath().normalize().toString(),
            unmatched_parse ? file(unmatched_parse).toAbsolutePath().normalize().toString() : null
        ]
    } else if (params.unmatched_normal_bam) {
        def bam = file(params.unmatched_normal_bam, checkIfExists: true)
        def bai = file(params.unmatched_normal_bai ?: "${params.unmatched_normal_bam}.bai", checkIfExists: true)
        unmatched = [
            bam.toAbsolutePath().normalize().toString(),
            bai.toAbsolutePath().normalize().toString(),
            params.unmatched_normal_nanomonsv ? file(params.unmatched_normal_nanomonsv).toAbsolutePath().normalize().toString() : null
        ]
    }
    if (unmatched && file(unmatched[0]).name == tumour_bam.name) {
        error("Sample ${meta.id}: the tumour and unmatched normal BAMs have the same file name (${tumour_bam.name}); rename one of them.")
    }

    return [meta + [matched: normal_bam ? true : false, unmatched_normal: unmatched], tumour_bam, tumour_bai, normal_bam ?: [], normal_bai ?: [], phased_vcf ?: [], sr_somatic_vcf ?: [], sr_germline_vcf ?: []]
}

//
// Get attribute from genome config file e.g. fasta
//
def getGenomeAttribute(attribute) {
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[ params.genome ].containsKey(attribute)) {
            return params.genomes[ params.genome ][ attribute ]
        }
    }
    return null
}

//
// Exit pipeline if incorrect --genome key provided
//
def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
            "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" +
            "  Currently, the available genome keys are:\n" +
            "  ${params.genomes.keySet().join(", ")}\n" +
            "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def callers = svCallers()
    def citation_text = [
            "Tools used in the workflow included:",
            callers.contains('nanomonsv') ? "nanomonsv (Shiraishi et al. 2023)," : "",
            callers.contains('savana') ? "SAVANA (Elrick et al. 2025)," : "",
            callers.contains('severus') ? "Severus (Keskus et al. 2025)," : "",
            "StructuralVariantAnnotation (Cameron et al. 2022),",
            "BCFtools (Danecek et al. 2021)",
            "and MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def callers = svCallers()
    def reference_text = [
            callers.contains('nanomonsv') ? "<li>Shiraishi Y, et al. (2023) Precise characterization of somatic complex structural variations from tumor/control paired long-read sequencing data with nanomonsv. Nucleic Acids Research 51(14):e74. doi: 10.1093/nar/gkad526</li>" : "",
            callers.contains('savana') ? "<li>Elrick H, et al. (2025) SAVANA: reliable analysis of somatic structural variants and copy number aberrations using long-read sequencing. Nature Methods. doi: 10.1038/s41592-025-02708-0</li>" : "",
            callers.contains('severus') ? "<li>Keskus AG, et al. (2025) Severus detects somatic structural variation and complex rearrangements in cancer genomes using long-read sequencing. Nature Biotechnology. doi: 10.1038/s41587-025-02618-8</li>" : "",
            "<li>Cameron DL, Dong R, Papenfuss AT. (2022) StructuralVariantAnnotation: a R/Bioconductor foundation for a caller-agnostic structural variant software ecosystem. Bioinformatics 38(7):2046-2048. doi: 10.1093/bioinformatics/btac042</li>",
            "<li>Danecek P, et al. (2021) Twelve years of SAMtools and BCFtools. GigaScience 10(2):giab008. doi: 10.1093/gigascience/giab008</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
