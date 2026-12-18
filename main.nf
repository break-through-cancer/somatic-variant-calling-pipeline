#!/usr/bin/env nextflow
/*
 * Somatic variant calling with optional consensus.
 *
 * Input: preprocessed tumor/normal BAM or CRAM files (one shared normal). No alignment is done.
 * Callers (pick any): MuTect1, DeepSomatic, Manta -> Strelka2.
 * Annotation (optional): run_funcotator annotates one VCF per sample (SNVs + indels together) with
 * Funcotator: the consensus VCF when there is one, otherwise each selected caller's own VCF.
 * Consensus: when run_consensus is on and at least two callers were selected, the callers'
 * calls are combined into a consensus VCF on top of each caller's own results.
 *
 * params.runs, normal_sample_name, normal_bam, normal_bam_index and callers are set by
 * .cirro/preprocess.py from the input dataset; the rest come from the launch form.
 */
nextflow.enable.dsl = 2

include { MUTECT1_CALLING   } from './subworkflows/local/mutect1_calling'
include { DEEPSOMATIC       } from './modules/local/deepsomatic'
include { BED_TABIX         } from './modules/local/manta'
include { MANTA_STRELKA     } from './subworkflows/local/manta_strelka'
include { CONSENSUS_CALLING } from './subworkflows/local/consensus_calling'
include { ANNOTATE_INPUTS   } from './subworkflows/local/annotate_inputs'
include { FUNCOTATOR        } from './modules/local/funcotator'

workflow {

    def KNOWN_CALLERS = ['mutect', 'deepsomatic', 'strelka']

    // -----------------------------------------------------------------------
    // Validate inputs
    // -----------------------------------------------------------------------
    if (!params.runs) {
        error "params.runs is empty -- did the Cirro preprocess.py hook run? (see .cirro/preprocess.py)"
    }
    if (!params.normal_bam || !params.normal_bam_index) {
        error "params.normal_bam / normal_bam_index are missing -- a matched normal is required"
    }
    if (!params.ref_fasta || !params.ref_fai) {
        error "Missing required reference params: ref_fasta, ref_fai"
    }

    def callers = params.callers.toString().tokenize(',').collect { it.trim() }.findAll { it }
    if (!callers) {
        error "No callers selected; tick at least one of MuTect1, DeepSomatic, Strelka"
    }
    def unknown = callers - KNOWN_CALLERS
    if (unknown) {
        error "Unknown caller(s): ${unknown.join(', ')}. Valid: ${KNOWN_CALLERS.join(', ')}"
    }

    def run_consensus = params.run_consensus.toString() == 'true'
    if (run_consensus && callers.size() < 2) {
        log.warn "run_consensus is on but only one caller (${callers[0]}) was selected; skipping consensus"
        run_consensus = false
    }

    if ('mutect' in callers) {
        if (!params.ref_dict) {
            error "MuTect1 needs ref_dict"
        }
        // MuTect1 (GATK3) reads BAM only
        def cram = (params.runs.collect { it.tumor_bam } + [params.normal_bam]).findAll { it.toString().endsWith('.cram') }
        if (cram) {
            error "MuTect1 cannot read CRAM, but the input has CRAM files (${cram.take(3).join(', ')}). " +
                  "Untick MuTect1 or provide BAMs."
        }
    }

    if ('deepsomatic' in callers) {
        def n_gpus   = params.num_gpus as int
        def per_part = (params.gpu_num_per_partition ?: 2) as int
        if (n_gpus < 1) {
            error "num_gpus must be >= 1"
        }
        if (params.run_partition.toString() == 'true') {
            // --run-partition (opt-in) needs at least 2 GPUs, num_gpus a multiple of gpu_num_per_partition
            // (tool default 2), and cannot be combined with an interval file.
            if (n_gpus < 2) {
                error "run_partition needs num_gpus >= 2"
            }
            if (n_gpus % per_part != 0) {
                error "num_gpus (${n_gpus}) must be a multiple of gpu_num_per_partition (${per_part})"
            }
            if (params.target_list) {
                error "DeepSomatic cannot use --run-partition together with calling intervals (pbrun: " +
                      "'--run-partition cannot work with intervals'). Clear the calling intervals or turn off run_partition."
            }
        }
        if (params.target_list && !params.target_list.toString().toLowerCase().endsWith('.bed')) {
            log.warn "DeepSomatic will receive ${params.target_list} as --interval-file; it has only been run with BED files."
        }
    }

    def run_funcotator = params.run_funcotator.toString() == 'true'
    if (run_funcotator) {
        if (!params.funcotator_data_sources && !params.funcotator_data_sources_url) {
            error "run_funcotator is on but no Funcotator data sources were given. Set funcotator_data_sources " +
                  "(a .tar.gz on S3) or funcotator_data_sources_url."
        }
        if (!(params.ref.toString() in ['hg19', 'hg38'])) {
            error "Funcotator supports ref hg19 or hg38, got: ${params.ref}"
        }
        if (!params.ref_dict) {
            error "Funcotator needs ref_dict"
        }
        if (!(params.funcotator_output_format.toString().toUpperCase() in ['MAF', 'VCF'])) {
            error "funcotator_output_format must be MAF or VCF, got: ${params.funcotator_output_format}"
        }
    }

    log.info "callers: ${callers.join(', ')} | consensus: ${run_consensus ? 'yes' : 'no'} | tumor samples: ${params.runs.size()}"

    // -----------------------------------------------------------------------
    // Inputs
    // -----------------------------------------------------------------------
    ref_fasta = file(params.ref_fasta, checkIfExists: true)
    ref_fai   = file(params.ref_fai,   checkIfExists: true)
    ref_dict  = params.ref_dict ? file(params.ref_dict, checkIfExists: true) : []

    normal_bam = file(params.normal_bam,       checkIfExists: true)
    normal_bai = file(params.normal_bam_index, checkIfExists: true)

    // (sampleName, tumor, tumor_index, normal, normal_index), one row per tumor
    paired_ch = Channel.fromList(
        params.runs.collect { r ->
            tuple(
                r.sample_name,
                file(r.tumor_bam,       checkIfExists: true),
                file(r.tumor_bam_index, checkIfExists: true),
                normal_bam,
                normal_bai
            )
        }
    )

    // -----------------------------------------------------------------------
    // Callers
    // -----------------------------------------------------------------------
    mutect_vcf      = Channel.empty()
    deepsomatic_vcf = Channel.empty()
    strelka_snvs    = Channel.empty()
    strelka_indels  = Channel.empty()

    if ('mutect' in callers) {
        MUTECT1_CALLING(
            paired_ch.map { name, t_bam, t_bai, n_bam, n_bai -> tuple(name, t_bam, t_bai) },
            normal_bam,
            normal_bai,
            ref_fasta,
            ref_fai,
            ref_dict
        )
        mutect_vcf = MUTECT1_CALLING.out.pass_vcf
    }

    if ('deepsomatic' in callers) {
        // Shared calling intervals (same file as MuTect1/Manta/Strelka); [] = genome-wide
        deepsomatic_intervals = params.target_list ? file(params.target_list, checkIfExists: true) : []
        DEEPSOMATIC(paired_ch, ref_fasta, ref_fai, deepsomatic_intervals)
        deepsomatic_vcf = DEEPSOMATIC.out.vcf
    }

    if ('strelka' in callers) {
        // Optional shared calling intervals for Manta/Strelka (converted to bgzipped BED + indexed)
        if (params.target_list) {
            BED_TABIX(file(params.target_list, checkIfExists: true))
            regions     = BED_TABIX.out.bed_gz
            regions_tbi = BED_TABIX.out.tbi
        } else {
            regions     = []
            regions_tbi = []
        }

        MANTA_STRELKA(
            paired_ch,
            params.normal_sample_name,
            ref_fasta,
            ref_fai,
            regions,
            regions_tbi
        )
        strelka_snvs   = MANTA_STRELKA.out.snvs
        strelka_indels = MANTA_STRELKA.out.indels
    }

    // -----------------------------------------------------------------------
    // Consensus
    // -----------------------------------------------------------------------
    consensus_vcf = Channel.empty()
    if (run_consensus) {
        CONSENSUS_CALLING(
            mutect_vcf,
            deepsomatic_vcf,
            strelka_snvs,
            strelka_indels,
            ref_fasta,
            ref_fai
        )
        consensus_vcf = CONSENSUS_CALLING.out.final_vcf
    }

    // -----------------------------------------------------------------------
    // Annotation (Funcotator)
    // -----------------------------------------------------------------------
    if (run_funcotator) {
        if (run_consensus) {
            // final_consensus.vcf.gz already holds the SNV and indel consensus in one VCF
            annotate_ch = consensus_vcf.map { sample, vcf, tbi ->
                tuple(sample, "${sample}.final_consensus".toString(), vcf, tbi)
            }
        } else {
            // no consensus: one VCF per selected caller (Strelka's SNVs and indels merged first)
            ANNOTATE_INPUTS(mutect_vcf, deepsomatic_vcf, strelka_snvs, strelka_indels)
            annotate_ch = ANNOTATE_INPUTS.out.vcfs
        }

        FUNCOTATOR(
            annotate_ch,
            ref_fasta,
            ref_fai,
            ref_dict,
            // a data sources URL, when given, is downloaded in the task and wins over the S3 path
            (params.funcotator_data_sources && !params.funcotator_data_sources_url) ? file(params.funcotator_data_sources, checkIfExists: true) : [],
            params.funcotator_transcript_list ? file(params.funcotator_transcript_list, checkIfExists: true) : [],
            params.funcotator_interval_list ? file(params.funcotator_interval_list, checkIfExists: true) : []
        )
    }
}
