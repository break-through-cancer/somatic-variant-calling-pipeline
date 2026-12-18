# somatic-variant-calling-pipeline

Somatic variant calling on preprocessed tumor/normal BAM or CRAM files, with an optional
consensus across the callers. One Nextflow DSL2 workflow, packaged for Cirro.

It replaces running the separate `mutect-1`, `deepsomatic`, sarek-Strelka and
`consensus-calling` pipelines and stitching their outputs together by hand: everything is
discovered from **one input dataset**, so no master samplesheet is needed.

```
BAM/CRAM  ->  MuTect1 ----------------\
          ->  DeepSomatic -------------+->  consensus (optional)
          ->  Manta -> Strelka2 -------/
                                              |
                                              +->  Funcotator annotation (optional)
```

## Input

One Cirro dataset of **preprocessed** (duplicate-marked, recalibrated) BAM or CRAM files, each
with its index. Alignment is not done here.

- Any sample whose name contains `PBMC` is the **normal**; everything else is a tumor
  (`NORMAL_NAME_MARKERS` in `.cirro/preprocess.py`).
- There must be exactly **one shared normal**; every tumor is paired with it.
- BAM is preferred over CRAM when a sample has both. **MuTect1 needs BAM**; the other callers take
  either, and the run fails at preprocess if MuTect1 is ticked and the inputs are CRAM.

`.cirro/preprocess.py` turns `ds.files` into the params `main.nf` reads (`runs`,
`normal_sample_name`, `normal_bam`, `normal_bam_index`, `callers`).

## Callers

| Caller | Reports | Notes |
|---|---|---|
| MuTect1 | SNVs | scatter/gather + optional ContEst; code from the standalone `mutect-1` pipeline |
| DeepSomatic | SNVs, indels | NVIDIA Parabricks on 1, 2 or 4 GPUs per sample; code from the standalone `deepsomatic` pipeline |
| Manta -> Strelka2 | SNVs, indels (+ SVs from Manta) | Manta runs first and its candidate small indels seed Strelka (`--indelCandidates`), as in nf-core/sarek |

Pick any combination on the launch form. One optional set of calling intervals (BED or interval list, `target_list`) applies to MuTect1, DeepSomatic, Manta and
Strelka (converted/compressed/indexed automatically for Manta/Strelka; DeepSomatic gets it as `--interval-file`); `wes` switches Manta/Strelka to targeted mode.

### DeepSomatic options

| Form field | Param | What it does |
|---|---|---|
| DeepSomatic GPUs per sample | `num_gpus` | 1, 2 or 4 GPUs per task. The GPUs requested from AWS Batch and `--num-gpus` always match. 1 GPU runs on 16 CPUs / 120 GB; 2 or 4 request a 4-GPU A10G host (48 vCPU, 192 GB first try, 352 GB on retry). |
| DeepSomatic streams per GPU | `num_streams_per_gpu` | `--num-streams-per-gpu` (1-6). More streams use more host memory. |
| DeepSomatic run partitions | `run_partition` | Opt-in `--run-partition`. Needs `num_gpus` >= 2, cannot be combined with calling intervals, and writes a plain VCF that is bgzipped afterwards (pbrun refuses `.gz` output with partitions). |
| DeepSomatic GPUs per partition | `gpu_num_per_partition` | Only with `run_partition`; `num_gpus` must be a multiple of it (default 2). |

On three WGS tumor/normal pairs (one run each, standalone pipeline), 4 GPUs ran about 3.3-3.5x faster and cost about 40% less in total than 1 GPU.
`--run-partition` did not beat 4 GPUs without it, so it is off by default: on the sample we inspected, the two halves of the genome finished 18 minutes apart and the run waited for the slower one.
`enable_gvcf` was removed (it matches the standalone pipeline).

## Consensus

On when **Generate consensus** is ticked and **two or more callers** are selected. It runs on top
of each caller's own results, which are always published.

How callers are combined depends on how many take part (k):

| k | rule |
|---|---|
| 3 | a variant must be called by at least 2 callers (n-1) |
| 2 | both callers must call it (intersection) |
| 1 | the caller's calls pass through (only happens for indels, e.g. MuTect1 + Strelka) |

SNVs use every selected caller. Indels use only the callers that report indels (not MuTect1).
Only `PASS` records count by default (`pass_only`), so DeepSomatic's `RefCall` records don't
count as support. The final VCF is the SNV consensus plus the indel consensus.

## Annotation (Funcotator, optional)

Tick **Annotate with Funcotator** to annotate one VCF per sample with GATK Funcotator. It is a Nextflow port of the
`Funcotate` task in `funcotator.wdl` (`btc-wdl-pipelines`, branch `funcotator-structured-input`).

What gets annotated, always as **one VCF with SNVs and indels together**:

| Situation | Annotated VCF |
|---|---|
| A consensus is made | `<sample>.final_consensus.vcf.gz` (already the SNV consensus plus the indel consensus) |
| No consensus | each selected caller's own VCF, `<sample>.<caller>`. Strelka's SNV and indel VCFs are merged first. |

Outputs (`<outdir>/<sample>/`): `<label>.funcotated.maf`, or `<label>.funcotated.vcf.gz` (+ `.tbi`) when the format is VCF.

| Form field | Param | Notes |
|---|---|---|
| Funcotator data sources | `funcotator_data_sources` | Defaults to `s3://btc-refdata/funcotator/funcotator_dataSources.v1.7.20200521s.tar.gz`, the one the production Funcotator pipeline uses. `funcotator_data_sources_url` (CLI only) downloads from a URL in each task instead, and wins when set. |
| Funcotator output format | `funcotator_output_format` | `MAF` (default) or `VCF`. `funcotator_compress` (default on) bgzips VCF output. |
| Funcotator: use gnomAD | `funcotator_use_gnomad` | Unpacks the gnomAD sources in the tarball; fails if there are none. |
| Funcotator transcript list | `funcotator_transcript_list` | Defaults to the production list `s3://btc-refdata/funcotator/transcriptList.exact_uniprot_matches.AKT1_CRLF2_FGFR1.txt`. When set it overrides the selection mode; clear it to use the mode. |
| Funcotator transcript selection | `funcotator_transcript_selection_mode` | `CANONICAL` (default) or `BEST_EFFECT`; only matters without a transcript list. |
| Funcotator intervals | `funcotator_interval_list` | Optional (`-L`); blank annotates every variant. |

Defaults follow the production Funcotator process (`btc-wdl-pipelines`, branch `funcotator`): GATK 4.2.4.0, MAF output, filtered variants removed (`funcotator_remove_filtered`, on), gnomAD off, 4 CPUs / 16 GB with memory doubled on retry.
Not on the form: `funcotator_remove_filtered`, `funcotator_center`, `funcotator_source`, `funcotator_extra_args` (anything else, e.g. `--annotation-default foo:bar`).
The tumor and normal barcodes are set to the tumor and normal sample names; the WDL left them as `Unknown`.
`gatk4_jar_override` and `gcs_project_for_requester_pays` were not ported.

## Outputs

Under `<outdir>/<sample>/`:

- `<sample>.mutect1.pass.vcf`, `<sample>.mutectv1.final.vcf`, call stats (MuTect1), and `<sample>.MuTect1.all.vcf` (every record, unfiltered; the only VCF that keeps force-called sites)
- `<sample>.deepsomatic.vcf.gz` (DeepSomatic)
- `<sample>_vs_<normal>.strelka.somatic_snvs.vcf.gz` / `.somatic_indels.vcf.gz` (Strelka)
- `manta/<sample>.manta.{somatic_sv,diploid_sv,candidate_sv,candidate_small_indels}.vcf.gz`
- `<sample>.final_consensus.vcf.gz`, `<sample>.consensus_log.txt`, `snv_*` / `indel_*` consensus files
- `<label>.funcotated.maf` or `.vcf.gz` (Funcotator, when ticked)

The caller names are in the filenames, the same as the standalone pipelines, so existing
downstream tools keep working.

## Layout

```
main.nf                         workflow: validation, caller selection, consensus
nextflow.config                 param defaults
modules/local/                  mutect1.nf, deepsomatic.nf, manta.nf, strelka.nf, consensus.nf, funcotator.nf
subworkflows/local/             mutect1_calling, manta_strelka, consensus_calling, annotate_inputs
.cirro/                         preprocess.py, process-form.json, process-input.json, process-compute.config
```

## Registering on Cirro

The process needs `usesSampleSheet: true`, and its parent process types must include whatever
produces your BAM/CRAM dataset (e.g. `process-nf-core-sarek-align-3-2`, `jenc-recalibrate`,
`ingest_aligned_bam`) so those datasets can be selected as input. Those producers need file
mapping rules that register the BAM/CRAM and index files to samples; otherwise `ds.files` is empty.

## Not included from the standalone pipelines

- MuTect1's force-calling-interval helpers (`make_force_calling_intervals`). `force_calling` still needs a `force_calling_intervals` list, and the run stops up front without one.
- The duplicate-marking check (inputs are assumed to be preprocessed).
- Alignment, BQSR and anything else upstream of variant calling.
