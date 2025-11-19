#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/rnaseqleo
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/rnaseqleo
    Website: https://nf-co.re/rnaseqleo
    Slack  : https://nfcore.slack.com/channels/rnaseqleo
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { RNASEQLEO }               from './workflows/rnaseqleo'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_rnaseqleo_pipeline'
include { PIPELINE_COMPLETION }     from './subworkflows/local/utils_nfcore_rnaseqleo_pipeline'
include { getGenomeAttribute }      from './subworkflows/local/utils_nfcore_rnaseqleo_pipeline'
// include { CREATE_ID_CSV; FETCHNGS; SUBSAMPLE_FASTQ; PRINT_FASTQC_STATISTICS } from './subworkflows/local/fetchngs_stub'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    GENOME PARAMETER VALUES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

params.fasta = getGenomeAttribute('fasta')

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NFCORE_RNASEQLEO {

    take:
        ch_samplesheet  // channel: samplesheet read in from --input
        ch_sra_ids      // optional list of SRA run accessions via --sra_ids
        ch_fastq_files  // fastq_files after fetching

    main:
        RNASEQLEO(
            ch_samplesheet,
            ch_sra_ids,
            ch_fastq_files
        )

    emit:
        multiqc_report = RNASEQLEO.out.multiqc_report
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   PROCESSES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
process CREATE_ID_CSV {
    tag "create_id_csv"

    input:
    // list of accessions or a single string
    val accession_ids

    output:
    path "accession_ids.csv", emit: csv

    script:
    def clean_ids = accession_ids.toString().replaceAll(/[\[\]\s]/, '')
    """
    echo "Creating accession ID CSV file..."
    echo "${clean_ids}" | tr ',' '\\n' > accession_ids.csv
    echo "Created accession_ids.csv:"
    cat accession_ids.csv
    """
}

process FETCHNGS {
    tag "fetchngs"
    // memory '8 GB'

    input:
    path sra_csv

    output:
    // Two outputs: the samplesheet and all fetched FASTQ files
    path "results/fetchngs/samplesheet/samplesheet.csv", emit: samplesheet
    path "results/fetchngs/fastq_raw/*.fastq.gz", emit: fastq_files

    script:
    """
    echo "Running fetchngs inside isolated directory"

    TMPDIR=fetchngs_run_\$(uuidgen)
    mkdir -p \$TMPDIR
    cd \$TMPDIR

    nextflow run https://github.com/nf-core/fetchngs -r 1.12.0 \\
        -profile docker \\
        --input ../${sra_csv} \\
        --outdir ../results/fetchngs \\
        --download_method ftp

    # Rename 'fastq' folder to 'fastq_raw' for clarity
    if [ -d ../results/fetchngs/fastq ]; then
        mv ../results/fetchngs/fastq ../results/fetchngs/fastq_raw
    fi

    cd ..
    rm -rf \$TMPDIR
    """
}

process SUBSAMPLE_FASTQ {

    tag "$meta.id"
    publishDir "${params.outdir}/results/subsampled_fastq", mode: 'copy'

    input:
        tuple val(meta), path(reads)

    output:
        tuple val(meta), path("subsample/*_subsample.fastq.gz"), emit: subsampled_fastq

    script:
    """
    set -euo pipefail
    echo "Subsampling first 40 lines per FASTQ for sample: ${meta.id}"
    echo "Reads from Nextflow: $reads"

    mkdir -p subsample

    echo "Files in working directory:"
    ls -lh

    for f in *.fastq.gz; do
        echo "  Processing \$f"

        fname=\$(basename "\$f")
        outname="subsample/\${fname%.fastq.gz}_subsample.fastq.gz"

        zcat "\$f" | head -n 40 | gzip > "\$outname"
    done
    """
}



process PRINT_FASTQC_STATISTICS {
    tag "${meta.id}"
    debug true

    input:
    tuple val(meta), path(fastqc_zip)

    output:
    tuple val(meta), path("*_fastqc.summary"), emit: summary

    script:
    """
    echo -e "\\n==============================================="
    echo " FASTQC SUMMARY for sample: ${meta.id}"
    echo "==============================================="

    for s in ${fastqc_zip}; do
        unzip -p "\$s" */summary.txt > "\${s%%.zip}_fastqc.summary"
        echo ""
        echo "---- Summary extracted from: \$(basename \$s) ----"
        # Colorize output: PASS=green, WARN=yellow, FAIL=red
        sed -e 's/^PASS/\\x1b[32mPASS\\x1b[0m/' \
            -e 's/^WARN/\\x1b[33mWARN\\x1b[0m/' \
            -e 's/^FAIL/\\x1b[31mFAIL\\x1b[0m/' \
            "\${s%%.zip}_fastqc.summary"
        echo ""
    done

    echo "-----------------------------------------------"
    echo " Finished printing FastQC summaries for ${meta.id}"
    echo "-----------------------------------------------"
    """
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:

        //
        // INITIALISATION: Run parameter validation only if --input is provided
        //
        if (params.input) {
            log.info "Running parameter validation for provided samplesheet: ${params.input}"
            PIPELINE_INITIALISATION(
                params.version,
                params.validate_params,
                params.monochrome_logs,
                args,
                params.outdir,
                params.input
            )
            ch_samplesheet = PIPELINE_INITIALISATION.out.samplesheet
        } else {
            log.info "Skipping parameter validation (no --input provided, using --sra_ids mode)"
            ch_samplesheet = Channel.empty()
        }

        //
        // Detect IDs and set up SRA channel
        //
        if (params.sra_ids) {
            if (file(params.sra_ids).exists()) {
                log.info "Detected SRA IDs file: ${params.sra_ids}"
                ch_sra_ids = Channel.fromPath(params.sra_ids, checkIfExists: true)

                // Use file directly as input CSV for fetchngs
                ch_id_csv = Channel.fromPath(params.sra_ids, checkIfExists: true)
            } else {
                log.info "Detected comma-separated SRA IDs: ${params.sra_ids}"
                def sra_list = params.sra_ids.split(',')*.trim()
                ch_sra_ids = Channel.of(sra_list)

                // Create CSV from the list for fetchngs
                ch_id_csv = CREATE_ID_CSV(Channel.value(sra_list)).csv
            }
        } else {
            ch_sra_ids = Channel.empty()
        }

        //
        // FETCHNGS MODE: Create CSV and run nf-core/fetchngs
        //
        if (params.sra_ids) {
            log.info "Creating accession CSV and running fetchngs..."
            FETCHNGS(ch_id_csv)

            ch_samplesheet = FETCHNGS.out.samplesheet
            ch_fastq_files_raw = FETCHNGS.out.fastq_files

            // report the names of the fetched FASTQ files
            ch_fastq_files_raw.collect { log.info "Fetched FASTQ: ${it}" }

            // ------------------------------------------------------------------
            // BUILD META + GROUP FASTQs (corrected version)
            // ------------------------------------------------------------------
            ch_fastq_meta = ch_fastq_files_raw
                // Expand the list into individual items
                .flatMap { files -> files }
                // Convert to nextflow File objects
                .map { f -> file(f) }
                // Extract sample ID from filename
                .map { f ->
                    def name = f.getBaseName()
                    def sample_id = name.replaceFirst(/_[12].*$/, '')
                    tuple(sample_id, f)
                }
                // Group all FASTQs by sample_id (→ R1/R2)
                .groupTuple()
                .map { sample_id, files ->
                    def meta = [ id: sample_id ]
                    // Ensure R1 then R2 order
                    def sorted_reads = files.sort { a, b -> a.name <=> b.name }
                    tuple(meta, sorted_reads)
                }

            ch_fastq_meta.view { "Paired FASTQs: ${it}" }


            //
            // Optional subsampling
            //
            if (params.subsample) {
                log.info "Subsampling FASTQ files (first ${params.subsample} reads or max 40 lines per file)"
                ch_subsampled = SUBSAMPLE_FASTQ(ch_fastq_meta)
                ch_final_fastq = ch_subsampled
            } else {
                ch_final_fastq = ch_fastq_meta
            }

        } else {
            log.info "Using provided samplesheet: ${params.input ?: 'none'}"
            // No SRA-based FASTQs; RNASEQLEO will rely on samplesheet
            ch_final_fastq = Channel.empty()
        }

        //
        // MAIN PIPELINE WORKFLOW
        //
        NFCORE_RNASEQLEO(
            ch_samplesheet,
            ch_sra_ids,
            ch_final_fastq
        )

        //
        // PIPELINE COMPLETION TASKS
        //
        PIPELINE_COMPLETION(
            params.email,
            params.email_on_fail,
            params.plaintext_email,
            params.outdir,
            params.monochrome_logs,
            params.hook_url,
            NFCORE_RNASEQLEO.out.multiqc_report
        )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
