//
// Somatic structural variant calling: nanomonsv, SAVANA and Severus, filtered to somatic PASS
// calls, converted to BEDPE and merged into one consensus call set per sample.
//
// Matched samples (tumour + normal): each caller compares the tumour against its normal.
// Tumour-only samples: each caller runs in its tumour-only mode
//   - nanomonsv: against the sample's unmatched normal (samplesheet unmatched_normal_bam, or
//                --unmatched_normal_bam; e.g. GIAB HG004/HG003 to match the sample's sex), if given
//   - SAVANA:    savana to (tumour-only model)
//   - Severus:   with the Severus panel of normals (--severus_pon)
// and the calls are then filtered against a panel of normals (--sv_pon) and, if given, the
// sample's short-read germline SV calls.
//

include { NANOMONSV_PARSE                         } from '../../../modules/nf-core/nanomonsv/parse/main'
include { NANOMONSV_GET                           } from '../../../modules/nf-core/nanomonsv/get/main'
include { SAVANA_RUN                              } from '../../../modules/nf-core/savana/run/main'
include { SAVANA_CLASSIFY                         } from '../../../modules/nf-core/savana/classify/main'
include { SAVANA_TO                               } from '../../../modules/nf-core/savana/to/main'
include { SEVERUS as SEVERUS_MATCHED              } from '../../../modules/nf-core/severus/main'
include { SEVERUS as SEVERUS_TUMOUR_ONLY          } from '../../../modules/nf-core/severus/main'
include { SR_PON                                  } from '../../../modules/local/sr_pon/main'
include { SV_FILTER                               } from '../../../modules/local/sv_filter/main'
include { VCF_TO_BEDPE                            } from '../../../modules/local/vcf_to_bedpe/main'
include { SV_CONSENSUS                            } from '../../../modules/local/sv_consensus/main'
include { SV_CONSENSUS as SV_CONSENSUS_WITH_SR    } from '../../../modules/local/sv_consensus/main'

// nanomonsv parse writes 8 files with these suffixes after its output prefix
def nanomonsvParseSuffixes() {
    return ['insertion.sorted.bed.gz', 'deletion.sorted.bed.gz', 'rearrangement.sorted.bedpe.gz', 'bp_info.sorted.bed.gz']
        .collectMany { suffix -> [suffix, "${suffix}.tbi".toString()] }
}

workflow SV_CALLING {

    take:
    ch_samples   // channel: [ meta, tumour_bam, tumour_bai, normal_bam, normal_bai, phased_vcf, sr_somatic_vcf, sr_germline_vcf ]
                 //          (meta.matched: true when a normal is given; meta.unmatched_normal: [bam, bai, parse
                 //          prefix] for tumour-only samples with an unmatched normal; missing files are [])
    ch_fasta     // channel: value [ meta, fasta, fai ]
    callers      // list: SV callers to run (nanomonsv, savana, severus)

    main:

    // [ meta, caller, vcf ]: each caller's somatic calls, before filtering
    def ch_caller_vcfs = channel.empty()

    def ch_branched = ch_samples.branch { meta, _tb, _ti, _nb, _ni, _pv, _srs, _srg ->
        matched: meta.matched
        tumour_only: true
    }

    //
    // nanomonsv: parse the tumour (and normal) reads, then call somatic SVs
    //
    if ('nanomonsv' in callers) {
        def ch_parse_in = ch_samples.flatMap { meta, tb, ti, nb, ni, _pv, _srs, _srg ->
            def reads = [[[id: meta.id, sample: meta.id, role: 'tumour'], tb, ti]]
            if (meta.matched) {
                reads << [[id: "${meta.id}.normal", sample: meta.id, role: 'normal'], nb, ni]
            }
            reads
        }

        // Unmatched normals of the tumour-only samples (meta.unmatched_normal: [bam, bai, parse
        // prefix]): each distinct BAM is parsed once, unless an earlier parse is given
        def ch_unmatched = ch_branched.tumour_only
            .filter { meta, _tb, _ti, _nb, _ni, _pv, _srs, _srg -> meta.unmatched_normal }
            .map { meta, _tb, _ti, _nb, _ni, _pv, _srs, _srg -> meta.unmatched_normal }
            .unique()
            .map { bam, bai, prefix -> [bam, bai, prefix ?: ''] }
            .groupTuple()
            .map { bam, bais, prefixes ->
                if (bais.unique().size() > 1 || prefixes.unique().size() > 1) {
                    error("Unmatched normal ${bam} is given with different indexes or nanomonsv parse prefixes in the samplesheet; use the same for every sample.")
                }
                [bam, bais[0], prefixes[0]]
            }
            .branch { _bam, _bai, prefix ->
                parsed: prefix
                to_parse: true
            }

        // Parse prefix: <BAM name>_unmatched (e.g. HG004_unmatched)
        ch_parse_in = ch_parse_in.mix(
            ch_unmatched.to_parse.map { bam, bai, _prefix ->
                [[id: "${file(bam).baseName}_unmatched", sample: bam, bai: bai, role: 'unmatched'], file(bam), file(bai)]
            }
        )

        NANOMONSV_PARSE(ch_parse_in)

        def ch_parsed = NANOMONSV_PARSE.out.insertions
            .join(NANOMONSV_PARSE.out.insertions_index, failOnMismatch: true, failOnDuplicate: true)
            .join(NANOMONSV_PARSE.out.deletions, failOnMismatch: true, failOnDuplicate: true)
            .join(NANOMONSV_PARSE.out.deletions_index, failOnMismatch: true, failOnDuplicate: true)
            .join(NANOMONSV_PARSE.out.rearrangements, failOnMismatch: true, failOnDuplicate: true)
            .join(NANOMONSV_PARSE.out.rearrangements_index, failOnMismatch: true, failOnDuplicate: true)
            .join(NANOMONSV_PARSE.out.bp_info, failOnMismatch: true, failOnDuplicate: true)
            .join(NANOMONSV_PARSE.out.bp_info_index, failOnMismatch: true, failOnDuplicate: true)
            .map { row -> [row[0], row[1..-1]] }
            .branch { meta, _files ->
                tumour: meta.role == 'tumour'
                normal: meta.role == 'normal'
                unmatched: meta.role == 'unmatched'
            }

        // [ unmatched BAM path, control meta, bam, bai, parsed files ]
        def ch_unmatched_control = ch_unmatched.parsed
            .map { bam, bai, prefix ->
                def parsed = nanomonsvParseSuffixes().collect { suffix -> file("${prefix}.${suffix}", checkIfExists: true) }
                [bam, [id: file(prefix).name], file(bam), file(bai), parsed]
            }
            .mix(
                ch_parsed.unmatched.map { meta, files -> [meta.sample, [id: meta.id], file(meta.sample), file(meta.bai), files] }
            )

        def ch_tumour = ch_samples
            .map { meta, tb, ti, nb, ni, _pv, _srs, _srg -> [meta.id, meta, tb, ti, nb, ni] }
            .join(ch_parsed.tumour.map { meta, files -> [meta.sample, files] }, failOnMismatch: true, failOnDuplicate: true)
            .branch { _id, meta, _tb, _ti, _nb, _ni, _files ->
                matched: meta.matched
                tumour_only: true
            }

        def ch_matched_get = ch_tumour.matched
            .join(ch_parsed.normal.map { meta, files -> [meta.sample, [id: meta.id], files] }, failOnMismatch: true, failOnDuplicate: true)
            .map { _id, meta, tb, ti, nb, ni, tfiles, nmeta, nfiles -> [[meta, tb, ti, tfiles], [nmeta, nb, ni, nfiles]] }

        // Tumour-only samples: against their unmatched normal, or with no control if none
        def ch_tumour_only = ch_tumour.tumour_only.branch { _id, meta, _tb, _ti, _nb, _ni, _files ->
            with_control: meta.unmatched_normal
            no_control: true
        }
        def ch_tumour_only_get = ch_tumour_only.with_control
            .map { _id, meta, tb, ti, _nb, _ni, tfiles -> [meta.unmatched_normal[0], meta, tb, ti, tfiles] }
            .combine(ch_unmatched_control, by: 0)
            .map { _bam, meta, tb, ti, tfiles, cmeta, cb, ci, cfiles -> [[meta, tb, ti, tfiles], [cmeta, cb, ci, cfiles]] }
            .mix(
                ch_tumour_only.no_control
                    .map { _id, meta, tb, ti, _nb, _ni, tfiles -> [[meta, tb, ti, tfiles], [[id: 'no_control'], [], [], []]] }
            )

        def ch_get = ch_matched_get.mix(ch_tumour_only_get).multiMap { tumour, control ->
            tumour: tumour
            control: control
        }

        // Simple repeats (--simple_repeat_bed, bgzipped + .tbi) and the non-matched
        // control panel (--nanomonsv_control_panel prefix, e.g. the HPRC panel)
        def simple_repeat     = params.simple_repeat_bed ? file(params.simple_repeat_bed, checkIfExists: true) : []
        def simple_repeat_tbi = params.simple_repeat_bed ? file("${params.simple_repeat_bed}.tbi", checkIfExists: true) : []
        def control_panel     = params.nanomonsv_control_panel
            ? nanomonsvParseSuffixes().collect { suffix -> file("${params.nanomonsv_control_panel}.${suffix}") }.findAll { f -> f.exists() }
            : []

        NANOMONSV_GET(ch_get.tumour, ch_get.control, ch_fasta, simple_repeat, simple_repeat_tbi, control_panel)
        ch_caller_vcfs = ch_caller_vcfs.mix(NANOMONSV_GET.out.result_vcf.map { meta, vcf -> [meta, 'nanomonsv', vcf] })
    }

    //
    // SAVANA: matched = savana run + classify; tumour-only = savana to
    //
    if ('savana' in callers) {
        def contigs = [[:], params.savana_contigs ? file(params.savana_contigs, checkIfExists: true) : []]

        SAVANA_RUN(
            ch_branched.matched.map { meta, tb, ti, nb, ni, _pv, _srs, _srg -> [meta, tb, ti, nb, ni] },
            ch_fasta,
            contigs
        )
        SAVANA_CLASSIFY(SAVANA_RUN.out.sv_breakpoints_vcf)

        // The phased SNP VCF, if given, is used for SAVANA's copy number (not for the SV calls)
        SAVANA_TO(
            ch_branched.tumour_only.map { meta, tb, ti, _nb, _ni, pv, _srs, _srg -> [meta, tb, ti, pv, [], []] },
            ch_fasta,
            contigs,
            [[:], []],
            [[:], '']
        )

        ch_caller_vcfs = ch_caller_vcfs
            .mix(SAVANA_CLASSIFY.out.somatic_vcf.map { meta, vcf -> [meta, 'savana', vcf] })
            .mix(SAVANA_TO.out.somatic_vcf.map { meta, vcf -> [meta, 'savana', vcf] })
    }

    //
    // Severus: matched against the normal; tumour-only with the Severus panel of normals
    //
    if ('severus' in callers) {
        def vntr_bed = [[:], params.severus_vntr_bed ? file(params.severus_vntr_bed, checkIfExists: true) : []]

        SEVERUS_MATCHED(
            ch_branched.matched.map { meta, tb, ti, nb, ni, pv, _srs, _srg -> [meta, tb, ti, nb, ni, pv] },
            vntr_bed,
            [[:], []]
        )
        SEVERUS_TUMOUR_ONLY(
            ch_branched.tumour_only.map { meta, tb, ti, _nb, _ni, pv, _srs, _srg -> [meta, tb, ti, [], [], pv] },
            vntr_bed,
            [[:], params.severus_pon ? file(params.severus_pon, checkIfExists: true) : []]
        )

        // Without a normal or --severus_pon, Severus writes no somatic_SVs/: use all its calls
        def ch_severus_tumour_only = params.severus_pon
            ? SEVERUS_TUMOUR_ONLY.out.somatic_vcf
            : SEVERUS_TUMOUR_ONLY.out.all_vcf

        ch_caller_vcfs = ch_caller_vcfs
            .mix(SEVERUS_MATCHED.out.somatic_vcf.map { meta, vcf -> [meta, 'severus', vcf] })
            .mix(ch_severus_tumour_only.map { meta, vcf -> [meta, 'severus', vcf] })
    }

    //
    // Short-read germline SV calls (tumour-only samples), formatted for filtering
    //
    SR_PON(
        ch_branched.tumour_only
            .filter { _meta, _tb, _ti, _nb, _ni, _pv, _srs, srg -> srg }
            .map { meta, _tb, _ti, _nb, _ni, _pv, _srs, srg -> [meta, srg] }
    )
    def ch_sr_pon = SR_PON.out.pon
        .map { meta, tsv -> [meta.id, tsv] }
        .mix(
            ch_samples
                .filter { meta, _tb, _ti, _nb, _ni, _pv, _srs, srg -> meta.matched || !srg }
                .map { meta, _tb, _ti, _nb, _ni, _pv, _srs, _srg -> [meta.id, []] }
        )

    //
    // Somatic PASS calls per caller. The short-read somatic calls (sr_somatic_vcf) only
    // have their PASS calls kept, and are used in the consensus with short reads.
    //
    def ch_filter_in = ch_caller_vcfs
        .map { meta, caller, vcf -> [meta.id, meta, caller, vcf] }
        .combine(ch_sr_pon, by: 0)
        .map { _id, meta, caller, vcf, sr_pon -> [meta, caller, !meta.matched, vcf, sr_pon] }
        .mix(
            ch_samples
                .filter { _meta, _tb, _ti, _nb, _ni, _pv, srs, _srg -> srs }
                .map { meta, _tb, _ti, _nb, _ni, _pv, srs, _srg -> [meta, 'short_read', false, srs, []] }
        )

    SV_FILTER(
        ch_filter_in,
        params.sv_pon ? file(params.sv_pon, checkIfExists: true) : []
    )

    VCF_TO_BEDPE(SV_FILTER.out.vcf)

    //
    // Consensus of the long-read callers, and of the long-read callers + short reads
    //
    def ch_lr_bedpes = VCF_TO_BEDPE.out.bedpe.filter { _meta, caller, _bedpe -> caller != 'short_read' }
    def ch_sr_bedpes = VCF_TO_BEDPE.out.bedpe.filter { _meta, caller, _bedpe -> caller == 'short_read' }

    def ch_consensus_txt   = channel.empty()
    def ch_consensus_bedpe = channel.empty()
    if (callers.size() >= 2) {
        SV_CONSENSUS(
            ch_lr_bedpes
                .map { meta, _caller, bedpe -> [groupKey(meta.id, callers.size()), meta, bedpe] }
                .groupTuple(remainder: true)
                .map { _id, metas, bedpes -> [metas[0], bedpes.sort { f -> f.name }] }
        )
        ch_consensus_txt   = SV_CONSENSUS.out.txt
        ch_consensus_bedpe = SV_CONSENSUS.out.bedpe
    }

    SV_CONSENSUS_WITH_SR(
        ch_lr_bedpes
            .mix(ch_sr_bedpes)
            .map { meta, caller, bedpe -> [meta.id, meta, caller, bedpe] }
            // only samples with short-read calls
            .combine(ch_sr_bedpes.map { meta, _caller, _bedpe -> meta.id }, by: 0)
            .map { _id, meta, _caller, bedpe -> [groupKey(meta.id, callers.size() + 1), meta, bedpe] }
            .groupTuple(remainder: true)
            .map { _id, metas, bedpes -> [metas[0], bedpes.sort { f -> f.name }] }
    )

    emit:
    vcf                   = SV_FILTER.out.vcf             // channel: [ meta, caller, vcf.gz, tbi ]
    bedpe                 = VCF_TO_BEDPE.out.bedpe        // channel: [ meta, caller, bedpe ]
    consensus_txt         = ch_consensus_txt              // channel: [ meta, txt ]
    consensus_bedpe       = ch_consensus_bedpe            // channel: [ meta, bedpe ]
    consensus_sr_txt      = SV_CONSENSUS_WITH_SR.out.txt   // channel: [ meta, txt ]
    consensus_sr_bedpe    = SV_CONSENSUS_WITH_SR.out.bedpe // channel: [ meta, bedpe ]
}
