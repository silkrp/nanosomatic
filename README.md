# silkrp/nanosomatic

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/silkrp/nanosomatic)
[![GitHub Actions CI Status](https://github.com/silkrp/nanosomatic/actions/workflows/nf-test.yml/badge.svg)](https://github.com/silkrp/nanosomatic/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/silkrp/nanosomatic/actions/workflows/linting.yml/badge.svg)](https://github.com/silkrp/nanosomatic/actions/workflows/linting.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

**silkrp/nanosomatic** calls somatic structural variants (SVs) in Oxford Nanopore whole-genome tumour samples, with or without a matched normal. It takes aligned BAMs (e.g. from [silkrp/nanomap](https://github.com/silkrp/nanomap)), runs three SV callers, keeps each caller's somatic calls, and merges them into one consensus call set per sample, in which every SV records which callers found it.

- **Matched and tumour-only samples in one run.** A sample with a normal BAM is called against it. A sample without one is called in each caller's tumour-only mode, then filtered against panels of normals.
- **Three callers:** [nanomonsv](https://github.com/friend1ws/nanomonsv), [SAVANA](https://github.com/cortes-ciriano-lab/savana) and [Severus](https://github.com/KolmogorovLab/Severus) (`--sv_callers` picks which).
- **One format for all callers:** each caller's calls are converted to BEDPE, so they can be compared and merged.
- **Short-read calls, if you have them:** a short-read somatic SV VCF (e.g. GRIDSS/GRIPSS) is added to a second consensus, and short-read germline SVs remove germline calls from tumour-only samples.

## Pipeline overview

```mermaid
flowchart TD
    S["samplesheet<br/>tumour BAM (+ normal BAM)"] --> M{"normal BAM?"}
    M -- yes --> MA["matched<br/>nanomonsv · SAVANA run + classify · Severus<br/>(tumour vs normal)"]
    M -- no --> TO["tumour-only<br/>nanomonsv vs unmatched normal · SAVANA to · Severus + PON"]
    MA --> F["PASS calls"]
    TO --> FT["PASS calls, then remove SVs in the<br/>panel of normals and short-read germline calls"]
    F --> B["BEDPE per caller"]
    FT --> B
    B --> C["consensus of the callers<br/>(per sample + cohort file)"]
    SR["short-read somatic SVs<br/>(optional)"] --> B
    B --> CS["consensus incl. short reads"]
```

1. **Call SVs**
   - matched: [nanomonsv](https://github.com/friend1ws/nanomonsv) (`parse` + `get` with the normal), [SAVANA](https://github.com/cortes-ciriano-lab/savana) (`run` + `classify`) and [Severus](https://github.com/KolmogorovLab/Severus) (`--control-bam`)
   - tumour-only: nanomonsv against an unmatched normal (`--unmatched_normal_bam`, e.g. GIAB HG004), `savana to` and Severus with its panel of normals (`--severus_pon`)
2. **Filter** ([bcftools](https://samtools.github.io/bcftools/)): keep PASS calls. For tumour-only samples, also remove SVs that match the panel of normals (`--sv_pon`) or the sample's short-read germline SVs (`sr_germline_vcf`).
3. **Convert to BEDPE** ([StructuralVariantAnnotation](https://bioconductor.org/packages/StructuralVariantAnnotation/)).
4. **Consensus:** group the callers' SVs that agree within `--sv_pos_tolerance` and `--sv_len_tolerance` (100 bp), one call set per sample and one for the cohort. `SUPPORT` gives the number of callers that found each SV.

## Quick start

You need [Nextflow](https://www.nextflow.io/docs/latest/getstarted.html#installation) ≥ 25.10.4 and Docker, Singularity/Apptainer or Conda.

**1. Samplesheet:** one row per tumour sample.

```csv title="samplesheet.csv"
sample,tumour_bam,normal_bam
PATIENT1_TUMOUR,/data/PATIENT1_TUMOUR.bam,/data/PATIENT1_NORMAL.bam
GSC_LINE_1,/data/GSC_LINE_1.bam,
```

| Column                       | Required | Description                                                                                                   |
| ---------------------------- | -------- | ------------------------------------------------------------------------------------------------------------- |
| `sample`                     | yes      | Sample name (no spaces).                                                                                      |
| `tumour_bam`                 | yes      | Tumour BAM, aligned to `--fasta`.                                                                             |
| `tumour_bai`                 |          | Its index (default: `<tumour_bam>.bai`).                                                                      |
| `normal_bam`                 |          | Matched normal BAM. Leave empty for tumour-only samples.                                                      |
| `normal_bai`                 |          | Its index (default: `<normal_bam>.bai`).                                                                      |
| `phased_vcf`                 |          | Phased germline SNPs: Severus `--phasing-vcf` (with haplotagged BAMs) and SAVANA's copy number (tumour-only). |
| `sr_somatic_vcf`             |          | Short-read somatic SVs (e.g. GRIPSS/PURPLE): their PASS calls go into a second consensus.                     |
| `sr_germline_vcf`            |          | Short-read germline SVs: removed from the tumour-only long-read calls.                                        |
| `unmatched_normal_bam`       |          | Tumour-only: unmatched normal for nanomonsv (overrides `--unmatched_normal_bam`, e.g. per sex).               |
| `unmatched_normal_nanomonsv` |          | Prefix of an earlier `nanomonsv parse` of that normal.                                                        |

**2. Run**

```bash
nextflow run silkrp/nanosomatic -r dev -profile singularity \
    --input samplesheet.csv --genome GRCh38 --outdir results \
    --simple_repeat_bed human_GRCh38_simpleRepeat.bed.gz \
    --nanomonsv_control_panel /path/hprc_year1_data_freeze_nanopore_guppy6_minimap2_2_24_merge_control_GRCh38 \
    --severus_vntr_bed human_GRCh38_no_alt_analysis_set.trf.bed \
    --savana_contigs contigs.chr.hg38.txt \
    --unmatched_normal_bam HG004.bam \
    --severus_pon PoN_1000G_hg38_extended.tsv.gz \
    --sv_pon gnomad_1kg_hmf_with_svtypes_pon.tsv.gz
```

Use the reference the BAMs were aligned to (`--fasta`, or `--genome` for iGenomes). The reference files above are optional but recommended; the last three are only used for tumour-only samples. Until the first release, use `-r dev`.

`nanomonsv parse` of a whole-genome unmatched normal can take days. It is done once per distinct normal; to reuse an earlier parse, give its prefix with `--unmatched_normal_nanomonsv /path/hg004.normal` (with `--unmatched_normal_bam`), or in the samplesheet's `unmatched_normal_nanomonsv` column.

> [!WARNING]
> Give pipeline parameters on the command line or with `-params-file`. Config files given with `-c` can set anything else (resources, executor, containers), but not parameters; see the [nf-core docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Main parameters

| Parameter                      | Default                    | Description                                                                                   |
| ------------------------------ | -------------------------- | --------------------------------------------------------------------------------------------- |
| `--input`                      |                            | Samplesheet (see above).                                                                      |
| `--outdir`                     |                            | Output directory.                                                                             |
| `--fasta` / `--genome`         |                            | Reference FASTA, or an iGenomes name.                                                         |
| `--sv_callers`                 | `nanomonsv,savana,severus` | SV callers to run.                                                                            |
| `--simple_repeat_bed`          |                            | nanomonsv: simple repeats (bgzipped BED + `.tbi`).                                            |
| `--nanomonsv_control_panel`    |                            | nanomonsv: prefix of a non-matched control panel (e.g. HPRC).                                 |
| `--unmatched_normal_bam`       |                            | nanomonsv, tumour-only samples: unmatched normal (e.g. GIAB HG004).                           |
| `--unmatched_normal_nanomonsv` |                            | Prefix of an earlier `nanomonsv parse` of the unmatched normal.                               |
| `--savana_contigs`             | all                        | SAVANA: contigs to call on.                                                                   |
| `--severus_vntr_bed`           |                            | Severus: tandem repeats BED.                                                                  |
| `--severus_pon`                |                            | Severus, tumour-only samples: panel of normals.                                               |
| `--sv_pon`                     |                            | Tumour-only samples: SV panel of normals to filter against.                                   |
| `--sv_pos_tolerance`           | `100`                      | Consensus: maximum breakpoint distance (bp).                                                  |
| `--sv_len_tolerance`           | `100`                      | Consensus: maximum SV length difference (bp).                                                 |
| `--sv_min_support`             | `1`                        | Consensus: minimum number of callers per reported SV (filter on `SUPPORT` for stricter sets). |

Run `nextflow run silkrp/nanosomatic --help` for all parameters, and see [usage](docs/usage.md) for details.

## Output

```
results/
├── svs/
│   ├── callers/
│   │   ├── nanomonsv/<sample>/   nanomonsv results
│   │   ├── savana/<sample>/      SAVANA results (and copy number, tumour-only with phased_vcf)
│   │   └── severus/<sample>/     Severus results
│   ├── somatic/<sample>/         <sample>.<caller>.somatic.vcf.gz (+ .tbi) and .bedpe: each caller's somatic calls
│   ├── consensus/                <sample>.consensus.somatic.svs.{txt,bedpe}, cohort.consensus.somatic.svs.{txt,bedpe}
│   └── consensus_with_sr/        the same, with the short-read calls (samples with sr_somatic_vcf)
├── multiqc/                      software versions and parameters
└── pipeline_info/                run reports, software versions
```

See [output](docs/output.md) for the columns of the consensus files.

## Testing

A small synthetic dataset is included in `tests/data/` (300 kb genome; a tumour with a deletion, an inversion, a tandem duplication and a translocation, and its normal). From a clone of the repository:

```bash
nextflow run . -profile test,docker --outdir results_test   # one matched, one tumour-only sample
nf-test test                                                # the same, checked against snapshots
```

## Credits

silkrp/nanosomatic was originally written by Ryan Silk.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
