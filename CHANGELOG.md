# silkrp/nanosomatic: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of silkrp/nanosomatic, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Somatic SV calling with nanomonsv, SAVANA and Severus, for matched (tumour + normal) and tumour-only samples in one samplesheet.
- Tumour-only filtering against a panel of normals (`--sv_pon`) and the sample's short-read germline SVs (`sr_germline_vcf`).
- Per-sample unmatched normal for nanomonsv (samplesheet `unmatched_normal_bam`, `unmatched_normal_nanomonsv`), e.g. to match each tumour-only sample's sex; `--unmatched_normal_bam` is the default. Each distinct normal is parsed once.
- Conversion of each caller's somatic calls to BEDPE, and a consensus call set per sample and for the cohort, with and without short-read somatic calls (`sr_somatic_vcf`).
- A synthetic test dataset (`tests/data/make_test_data.sh`) with known somatic and germline SVs, and an nf-test that checks they are found or removed.

### `Fixed`

Changes from the benchmarking scripts this pipeline is based on (`benchmarking/svs/{matched,unmatched}.sh`):

- PON / short-read annotation (`vcf_pon_annotator.py`, `vcf_sr_annotator.py`): the mate record of a breakend pair on one chromosome was compared with the panel from its own position, so it never matched; the first record was removed as germline and its mate kept as somatic (2,129 SAVANA pairs in one tumour-only sample). Both records are now compared the same way.
- The annotators failed on records with missing multi-value FORMAT fields (e.g. nanomonsv 0.9's `VR_HP_BP1` for the control). Such values are now left missing.
- The annotators sorted the panel again for every variant; each chromosome's panel is now sorted once (same output, much faster).

Pipeline:

- Cohort consensus files (`cohort.consensus*.svs.{txt,bedpe}`) are now in sample order; before, the samples were in the order their consensus finished, so rows of different samples at the same position could swap between runs.
- Tests: SAVANA numbers its calls in the order its parallel workers finish, so its call IDs differ between runs. The test snapshot now records the SAVANA and consensus files with the IDs removed, instead of their md5, so it is stable.

### `Dependencies`

| Tool                        | Version |
| --------------------------- | ------- |
| nanomonsv                   | 0.9.0   |
| SAVANA                      | 1.3.8   |
| Severus                     | 1.7     |
| bcftools                    | 1.25    |
| pysam                       | 0.24.1  |
| StructuralVariantAnnotation | 1.26.0  |

### `Deprecated`
