// One VCF (SNVs + indels together) per sample and caller, ready for Funcotator.
//
// Used when no consensus was made. Each selected caller's calls are annotated on their own.
// Strelka writes SNVs and indels as separate VCFs, so they are merged into one first (the same
// merge the consensus step uses); MuTect1 and DeepSomatic already give one VCF. Every VCF is
// sorted, bgzipped and indexed.

include { CONCAT_STRELKA } from '../../modules/local/consensus'
include { ENSURE_INDEX   } from '../../modules/local/consensus'

workflow ANNOTATE_INPUTS {

    take:
    mutect_vcf        // (sampleName, vcf)       -- empty channel if MuTect1 did not run
    deepsomatic_vcf   // (sampleName, vcf)       -- empty channel if DeepSomatic did not run
    strelka_snvs      // (sampleName, vcf, tbi)  -- empty channel if Strelka did not run
    strelka_indels    // (sampleName, vcf, tbi)

    main:

    strelka_ch = CONCAT_STRELKA(
        strelka_snvs
            .join(strelka_indels)
            .map { sample, snv_vcf, snv_tbi, indel_vcf, indel_tbi -> tuple(sample, snv_vcf, indel_vcf) }
    )

    // caller_id = "<sample>__<caller>"
    vcf_ch = mutect_vcf
        .map { sample, vcf -> tuple("${sample}__mutect".toString(), vcf) }
        .mix( deepsomatic_vcf.map { sample, vcf -> tuple("${sample}__deepsomatic".toString(), vcf) } )
        .mix( strelka_ch )

    indexed = ENSURE_INDEX(vcf_ch)

    emit:
    // (sampleName, label, vcf, tbi), label = "<sample>.<caller>"
    vcfs = indexed.map { caller_id, vcf, tbi ->
        def parts = caller_id.split('__')
        tuple(parts[0], "${parts[0]}.${parts[1]}".toString(), vcf, tbi)
    }
}
