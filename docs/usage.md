# silkrp/nanosomatic: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

silkrp/nanosomatic calls somatic structural variants (SVs) in Oxford Nanopore whole-genome tumour BAMs, with or without a matched normal, using nanomonsv, SAVANA and Severus. It merges the three callers' somatic calls into one consensus call set per sample.

## Samplesheet

Give the samplesheet with `--input`: a CSV with a header row and one row per tumour sample.

```csv title="samplesheet.csv"
sample,tumour_bam,tumour_bai,normal_bam,normal_bai,phased_vcf,sr_somatic_vcf,sr_germline_vcf
PATIENT1_TUMOUR,/data/P1_T.bam,,/data/P1_N.bam,,,/data/P1.purple.sv.vcf.gz,
GSC_LINE_1,/data/GSC1.bam,,,,/data/GSC1.phased.vcf.gz,/data/GSC1.purple.sv.vcf.gz,/data/GSC1.purple.sv.germline.vcf.gz
```

Only `sample` and `tumour_bam` are required; empty columns can be left out of the header.

| Column                       | Description                                                                                                                                                                                                                       |
| ---------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`                     | Sample name, no spaces. Used for every output file name.                                                                                                                                                                          |
| `tumour_bam`                 | Tumour BAM, aligned to the reference given with `--fasta` / `--genome`.                                                                                                                                                           |
| `tumour_bai`                 | Tumour BAM index. Default: `<tumour_bam>.bai`.                                                                                                                                                                                    |
| `normal_bam`                 | Matched normal BAM. With it the sample is run as **matched**; without it as **tumour-only**. Its file name must differ from the tumour's.                                                                                         |
| `normal_bai`                 | Normal BAM index. Default: `<normal_bam>.bai`.                                                                                                                                                                                    |
| `phased_vcf`                 | Phased germline SNP VCF. Severus uses it (`--phasing-vcf`) for haplotype-specific calls; it is meant for BAMs haplotagged with the same VCF. SAVANA uses it for copy number in tumour-only samples. SV calls are made without it. |
| `sr_somatic_vcf`             | Short-read somatic SV VCF (e.g. GRIPSS or PURPLE from oncoanalyser). Its PASS calls are added to a second consensus (`consensus_with_sr/`), labelled `SHORT_READ`.                                                                |
| `sr_germline_vcf`            | Short-read germline SV VCF. Tumour-only samples: long-read calls that match one of its SVs are removed as germline. Not used for matched samples.                                                                                 |
| `unmatched_normal_bam`       | Tumour-only samples: unmatched normal BAM for nanomonsv (index `<bam>.bai`). Overrides `--unmatched_normal_bam`, e.g. to match the sample's sex. Ignored for matched samples.                                                     |
| `unmatched_normal_nanomonsv` | Prefix of an earlier `nanomonsv parse` of this sample's `unmatched_normal_bam`, to skip parsing it again.                                                                                                                         |

## Matched and tumour-only samples

|           | Matched (with `normal_bam`)                                 | Tumour-only                                                                                                  |
| --------- | ----------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------ |
| nanomonsv | `parse` tumour and normal, `get` with the normal as control | `get` with the unmatched normal (column or `--unmatched_normal_bam`) as control (or no control if not given) |
| SAVANA    | `savana run` with the normal, then `savana classify`        | `savana to` (tumour-only model)                                                                              |
| Severus   | `--control-bam` normal; `somatic_SVs/severus_somatic.vcf`   | `--PON` from `--severus_pon`; `somatic_SVs/severus_somatic.vcf` (`all_SVs/` without a PON)                   |
| Filtering | PASS calls                                                  | PASS calls, minus SVs in `--sv_pon` (`INFO/MUT_TYPE`) and in `sr_germline_vcf` (`INFO/SR_CALLS`)             |

Both kinds of sample can be in one samplesheet.

### Panels of normals (tumour-only samples)

`--sv_pon` is a gzipped, comma-separated file with one SV per line and no header:

```
chrom1,pos1,chrom2,pos2,ci1,ci2,svtype,frequency
chr1,10023,chr1,10108,0,0,DEL,0
```

A call is germline when a panel SV joins the same chromosomes and the difference in first breakpoint plus the difference in length (or second breakpoint, for translocations) is at most 150 bp, with at most 50 bp of that from the length; or when it is within the panel SV's confidence intervals plus 150 bp. This is Severus's PON matching. The short-read germline calls are matched in the same way, with 50 bp in place of 150 bp.

`--severus_pon` is Severus's own panel of normals (e.g. `PoN_1000G_hg38_extended.tsv.gz` from the Severus repository). Without it, Severus has no somatic call set for tumour-only samples, and all its PASS calls are used (then filtered with `--sv_pon`, if given).

### Unmatched normal for nanomonsv

For tumour-only samples, nanomonsv can compare against an unrelated normal sample (e.g. GIAB HG004, aligned the same way) with `--unmatched_normal_bam`. To use a different normal for some samples, e.g. a male normal (HG003) for male tumours and a female one (HG004) for female tumours, give it in the samplesheet's `unmatched_normal_bam` column; samples without one use `--unmatched_normal_bam`. The pipeline parses each distinct normal once (`nanomonsv parse`), which can take days for a whole genome. To reuse an earlier parse, give its prefix (`unmatched_normal_nanomonsv` column, or for `--unmatched_normal_bam`):

```bash
--unmatched_normal_bam /path/HG004.bam --unmatched_normal_nanomonsv /path/nanomonsv/hg004/hg004.normal
```

The prefix is the path without the `.insertion.sorted.bed.gz`, `.deletion.sorted.bed.gz`, `.rearrangement.sorted.bedpe.gz` and `.bp_info.sorted.bed.gz` suffixes (and their `.tbi`).

## Reference files

| Parameter                   | Used by                | Example                                                                                                                |
| --------------------------- | ---------------------- | ---------------------------------------------------------------------------------------------------------------------- |
| `--fasta` / `--genome`      | all                    | the FASTA the BAMs were aligned to. Its index must be `<fasta>.fai` (made if missing).                                 |
| `--simple_repeat_bed`       | nanomonsv              | `human_GRCh38_simpleRepeat.bed.gz` (+ `.tbi`)                                                                          |
| `--nanomonsv_control_panel` | nanomonsv              | prefix of the HPRC control panel, e.g. `.../hprc_year1_data_freeze_nanopore_guppy6_minimap2_2_24_merge_control_GRCh38` |
| `--savana_contigs`          | SAVANA                 | `contigs.chr.hg38.txt` (one contig per line)                                                                           |
| `--severus_vntr_bed`        | Severus                | `human_GRCh38_no_alt_analysis_set.trf.bed`                                                                             |
| `--severus_pon`             | Severus, tumour-only   | `PoN_1000G_hg38_extended.tsv.gz`                                                                                       |
| `--sv_pon`                  | filtering, tumour-only | `gnomad_1kg_hmf_with_svtypes_pon.tsv.gz`                                                                               |

All are optional, but the callers are more specific with them.

## Choosing callers

`--sv_callers` takes a comma-separated list, e.g. `--sv_callers nanomonsv,severus`. With one caller there is no consensus, unless a sample has short-read calls.

## Consensus

Calls of different callers are the same SV when both breakpoints are within `--sv_pos_tolerance` bp (default 100) and their lengths differ by at most `--sv_len_tolerance` bp (default 100). Every SV found by any caller is reported (`--sv_min_support 1`), and `SUPPORT` gives the number of callers (input files) that found it: filter on it for a stricter set (e.g. `SUPPORT >= 2`), or set `--sv_min_support 2`.

## Tool arguments

Tool arguments are set in [`conf/modules.config`](../conf/modules.config). To change them, give a config file with `-c`, for example for nanomonsv's preset for Dorado SUP data:

```groovy title="custom.config"
process {
    withName: 'NANOMONSV_GET' {
        ext.args = { "--qv20" + (params.nanomonsv_control_panel ? " --control_panel_prefix ${params.nanomonsv_control_panel.toString().tokenize('/')[-1]}" : '') }
    }
}
```

## Running the pipeline

```bash
nextflow run silkrp/nanosomatic -r dev -profile singularity --input samplesheet.csv --genome GRCh38 --outdir results
```

This will launch the pipeline with the `singularity` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources), other infrastructural tweaks (such as output directories), or module arguments (args).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull silkrp/nanosomatic
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker or Singularity.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/docs/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/usage/configuration#max-resources) and [tuning workflow resources](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources) section of the nf-core website.

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
