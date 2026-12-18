// Funcotator annotation, ported from the Funcotate task of funcotator.wdl
// (break-through-cancer/btc-wdl-pipelines, branch funcotator-structured-input).
//
// Params used: outdir, ref, normal_sample_name, funcotator_output_format, funcotator_compress,
// funcotator_use_gnomad, funcotator_transcript_selection_mode, funcotator_remove_filtered,
// funcotator_extra_args, funcotator_data_sources_url. Defaults follow the production Funcotator
// process (btc-wdl-pipelines, branch funcotator): GATK 4.2.4.0, data sources v1.7.20200521s,
// filtered variants removed.
//
// Differences from the WDL:
//   * tumor_barcode / normal_barcode default to the tumor sample name and the normal sample name
//     (the WDL used "Unknown" unless control_id / case_id were given).
//   * the data sources can be staged from S3 (a path) or downloaded in the task from a URL.
//   * the MAF "placeholder index" is not created; the index output is optional.
//   * not carried over: gatk4_jar_override, gcs_project_for_requester_pays,
//     annotation_defaults / annotation_overrides / excluded fields as separate inputs (pass them
//     through funcotator_extra_args, e.g. "--annotation-default Center:BROAD").

// Extension of the annotated file: maf, vcf.gz or vcf
def funcotatedExt() {
    params.funcotator_output_format.toString().toUpperCase() == 'MAF' ? 'maf' :
        (params.funcotator_compress.toString() == 'true' ? 'vcf.gz' : 'vcf')
}

process FUNCOTATOR {
    tag "${label}"
    label 'process_high'
    container "broadinstitute/gatk:4.2.4.0"   // same GATK as the production Funcotator process
    publishDir "${params.outdir}/${sample_id}", mode: 'copy'
    errorStrategy 'retry'
    maxRetries 2

    input:
    tuple val(sample_id), val(label), path(vcf), path(tbi)
    path ref_fasta
    path ref_fai
    path ref_dict
    path data_sources            // Funcotator data sources .tar.gz, or [] when data_sources_url is used
    path transcript_list         // optional list of transcript IDs, or []
    path interval_list           // optional intervals to traverse (-L), or []

    output:
    tuple val(sample_id), path("${label}.funcotated.${funcotatedExt()}"), emit: annotated
    path "${label}.funcotated.*.{tbi,idx}", optional: true, emit: index

    script:
    def fmt        = params.funcotator_output_format.toString().toUpperCase()
    def out_file   = "${label}.funcotated.${funcotatedExt()}"
    def java_mem   = task.memory ? Math.max(task.memory.toMega() - 1024, 1024) : 2048
    def tsm        = params.funcotator_transcript_selection_mode ? "--transcript-selection-mode ${params.funcotator_transcript_selection_mode}" : ''
    def tlist      = transcript_list ? "--transcript-list ${transcript_list}" : ''
    def ilist      = interval_list ? "-L ${interval_list}" : ''
    def rm_filt    = params.funcotator_remove_filtered.toString() == 'true' ? '--remove-filtered-variants' : ''
    def tumor      = sample_id
    def normal     = params.normal_sample_name ?: 'Unknown'
    """
    set -euo pipefail

    if [ "${fmt}" != "MAF" ] && [ "${fmt}" != "VCF" ]; then
        echo "ERROR: funcotator_output_format must be MAF or VCF, got ${fmt}" >&2
        exit 1
    fi

    # ---- Data sources (validated before the long extraction) ----
    mkdir datasources_dir
    if [ -n "${params.funcotator_data_sources_url ?: ''}" ]; then
        echo "Downloading data sources from ${params.funcotator_data_sources_url ?: ''}"
        curl -fL --retry 5 --retry-delay 10 -o data_sources.tar.gz "${params.funcotator_data_sources_url ?: ''}"
        ds_tar=data_sources.tar.gz
    else
        ds_tar="${data_sources}"
    fi
    echo "Extracting data sources tar/gzip file..."
    tar zxf "\${ds_tar}" -C datasources_dir --strip-components 1
    DATA_SOURCES_FOLDER="\$PWD/datasources_dir"

    # gnomAD ships as tarballs inside the data sources and is only used once unpacked
    if [ "${params.funcotator_use_gnomad}" = "true" ]; then
        echo "Enabling gnomAD..."
        for potential_gnomad_gz in gnomAD_exome.tar.gz gnomAD_genome.tar.gz ; do
            if [ -f "\${DATA_SOURCES_FOLDER}/\${potential_gnomad_gz}" ]; then
                (cd "\${DATA_SOURCES_FOLDER}" && tar -zxf "\${potential_gnomad_gz}")
            else
                echo "ERROR: Cannot find gnomAD folder: \${potential_gnomad_gz}" >&2
                exit 1
            fi
        done
    fi

    # ---- Run Funcotator ----
    gatk --java-options "-Xmx${java_mem}m" Funcotator \\
        --data-sources-path "\${DATA_SOURCES_FOLDER}" \\
        --ref-version ${params.ref} \\
        --output-file-format ${fmt} \\
        -R ${ref_fasta} \\
        -V ${vcf} \\
        -O ${out_file} \\
        ${ilist} \\
        --annotation-default normal_barcode:${normal} \\
        --annotation-default tumor_barcode:${tumor} \\
        --annotation-default Center:${params.funcotator_center ?: 'Unknown'} \\
        --annotation-default source:${params.funcotator_source ?: 'Unknown'} \\
        ${tsm} ${tlist} ${rm_filt} ${params.funcotator_extra_args ?: ''}

    test -s ${out_file}
    """
}
