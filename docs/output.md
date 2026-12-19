# silkrp/nanosomatic: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [SV callers](#sv-callers): nanomonsv, SAVANA and Severus
- [Somatic calls](#somatic-calls): each caller's somatic PASS calls, filtered for tumour-only samples, as VCF and BEDPE
- [Consensus](#consensus): the callers' calls merged, per sample and for the cohort
- [MultiQC](#multiqc): software versions and parameters
- [Pipeline information](#pipeline-information): report metrics generated during the workflow execution

### SV callers

<details markdown="1">
<summary>Output files</summary>

- `svs/callers/nanomonsv/<sample>/`
  - `<sample>.nanomonsv.result.{txt,vcf}`: SV calls.
  - `<sample>.nanomonsv.sbnd.result.{txt,vcf}`: single breakend calls.
  - `<sample>.nanomonsv.supporting_read.txt`: reads supporting each call.
- `svs/callers/savana/<sample>/`
  - `<sample>.sv_breakpoints.{vcf,bedpe}`: all breakpoints, before classification.
  - `<sample>.classified.vcf`: all breakpoints, with SAVANA's classification (`INFO/CLASS`).
  - `<sample>.classified.somatic.{vcf,bedpe}`: the somatic calls (used by the pipeline).
  - `<sample>.sv_breakpoints_read_support.tsv`, `<sample>.inserted_sequences.fa`: read support and inserted sequences.
  - Tumour-only samples with a `phased_vcf`: copy number (`*_segmented_absolute_copy_number.tsv`, `*_fitted_purity_ploidy.tsv` and others).
- `svs/callers/severus/<sample>/`
  - `somatic_SVs/severus_somatic.vcf`: somatic calls (matched samples, and tumour-only samples with `--severus_pon`).
  - `all_SVs/severus_all.vcf`: all calls (used for tumour-only samples without `--severus_pon`).
  - `breakpoints_double.csv`, `read_qual.txt`, `severus.log`: breakpoints, read statistics and log.

</details>

The callers' own output, as they write it. See the [nanomonsv](https://github.com/friend1ws/nanomonsv), [SAVANA](https://github.com/cortes-ciriano-lab/savana) and [Severus](https://github.com/KolmogorovLab/Severus) documentation.

### Somatic calls

<details markdown="1">
<summary>Output files</summary>

- `svs/somatic/<sample>/`
  - `<sample>.<caller>.somatic.vcf.gz` (+ `.tbi`): the caller's somatic PASS calls, sorted. For tumour-only samples, without the calls that match the panel of normals (`--sv_pon`) or the short-read germline calls.
  - `<sample>.<caller>.somatic.bedpe`: the same calls as BEDPE, one row per SV.
  - `<sample>.short_read.somatic.{vcf.gz,bedpe}`: the PASS calls of `sr_somatic_vcf`, if given.

</details>

`<caller>` is `nanomonsv`, `savana` or `severus`. The BEDPE columns are `chrom1 start1 end1 chrom2 start2 end2 name score strand1 strand2 svtype id sample caller`, made with StructuralVariantAnnotation (`svtype`: DEL, INS, DUP, INV, CTX or BND).

### Consensus

<details markdown="1">
<summary>Output files</summary>

- `svs/consensus/`
  - `<sample>.consensus.somatic.svs.txt`: the consensus SVs of the long-read callers.
  - `<sample>.consensus.somatic.svs.bedpe`: the same SVs as BEDPE.
  - `cohort.consensus.somatic.svs.{txt,bedpe}`: all samples in one file.
- `svs/consensus_with_sr/`: the same, with the short-read calls as a fourth call set (samples with `sr_somatic_vcf` only).

</details>

Calls of different callers are grouped as one SV when their breakpoints are within `--sv_pos_tolerance` and their lengths within `--sv_len_tolerance`. Columns of the `.txt` file:

| Column                      | Description                                                                 |
| --------------------------- | --------------------------------------------------------------------------- |
| `CHR1`, `POS1`, `END1`      | First breakpoint.                                                           |
| `CHR2`, `POS2`, `END2`      | Second breakpoint.                                                          |
| `SVTYPE`                    | SV type.                                                                    |
| `LENGTH`                    | SV length (0 for translocations).                                           |
| `SUPPORT`                   | Number of call sets (callers) with the SV.                                  |
| `SOURCES`                   | The BEDPE files with the SV.                                                |
| `SV_IDS`, `SAMPLES`         | The callers' IDs of the SV, and the sample.                                 |
| `CALLERS`                   | The callers' names, once per call (a caller can have more than one call in a group). |
| `STRANDS`                   | Breakpoint orientations of the calls (e.g. `+-`).                           |

The BEDPE file has the same SVs, with the standard BEDPE columns first.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

The MultiQC report lists the software versions and the parameters of the run. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
