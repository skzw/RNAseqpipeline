/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { TRIMGALORE } from '../modules/nf-core/trimgalore/main'
include { SALMON_INDEX} from '../modules/nf-core/salmon/index/main'
include { SALMON_QUANT } from '../modules/nf-core/salmon/quant/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_rnaseqleo_pipeline'
include { SAMTOOLS_SORT }         from '../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX }        from '../modules/nf-core/samtools/index/main'
include { SUBREAD_FEATURECOUNTS }         from '../modules/nf-core/subread/featurecounts/main'
include { GFFREAD } from '../modules/nf-core/gffread/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PROCESSES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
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
        # PASS=green, WARN=yellow, FAIL=red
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

workflow RNASEQLEO {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    ch_sra_ids     // optional list of SRA run accessions via command line
    ch_fastq_files // fastq_files [ meta, [reads] ]

    main:
    log.info "Starting nf-core/rnaseqleo main analysis"
    ch_versions = Channel.empty()
    ch_multiqc_files = Channel.empty()


    ch_fastq_files.view { "FASTQ input to workflow: ${it}" }


    // --------------------------------------------------------------------------
    // FastQC
    // --------------------------------------------------------------------------
    ch_fastqc = FASTQC(ch_fastq_files)
    ch_fastqc_summary = PRINT_FASTQC_STATISTICS(ch_fastqc.zip)


    // --------------------------------------------------------------------------
    // Trimming
    // --------------------------------------------------------------------------
    ch_trimmed = TRIMGALORE(ch_fastq_files)
    ch_trimmed_reads = TRIMGALORE.out.reads
    ch_trimmed_reads.view { "TrimGalore output: ${it}" }



    // --------------------------------------------------------------------------
    // Genome configuration
    // --------------------------------------------------------------------------
    if (params.genome && !params.igenomes_ignore) {
        if (!params.genomes.containsKey(params.genome)) {
            exit 1, "ERROR: Genome '${params.genome}' not found in conf/genomes.config"
        }

        def genome_conf = params.genomes[params.genome]

        if (!params.fasta && genome_conf.containsKey('fasta'))
            params.fasta = file(genome_conf.fasta)

        if (!params.gtf && genome_conf.containsKey('gtf'))
            params.gtf = file(genome_conf.gtf)

        if (!params.salmon_index && genome_conf.containsKey('salmon_index'))
            params.salmon_index = file(genome_conf.salmon_index)

        log.info "Loaded genome configuration for '${params.genome}'"
        log.info "  FASTA: ${params.fasta}"
        log.info "  GTF:   ${params.gtf}"
    }

    // --------------------------------------------------------------------------
    //  GFFREAD (generate transcript FASTA if needed)
    // --------------------------------------------------------------------------
    //ch_transcripts = Channel.empty()

    if (params.salmon_index) {
        log.info "Using provided Salmon index at: ${params.salmon_index}"
        // skip transcriptome generation
    } else {
        log.info "No Salmon index provided — building index from FASTA and GTF"

        // Create channels for inputs
        ch_gtf   = Channel.value(file(params.gtf))
        ch_fasta = Channel.value(file(params.fasta))

        // Add metadata tuple for GFFREAD
        ch_meta_gtf = ch_gtf.map { gtf -> tuple([id: 'ref'], gtf) }

        // Run GFFREAD: generates transcripts.fasta from genome.fa + genes.gtf
        ch_transcript_fasta = GFFREAD(ch_meta_gtf, ch_fasta)

        // Extract transcript FASTA from GFFREAD output
        ch_transcripts = ch_transcript_fasta.gffread_fasta.map { tuple -> tuple[1] }

        // print the file path of the generated transcript FASTA
        ch_transcripts.collect { fasta ->
            log.info "Generated transcript FASTA at: ${fasta}"
        }

        log.info "Transcript FASTA channel created from GFFREAD output"

        // run Salmon index creation

        ch_salmon_index = SALMON_INDEX(
        ch_fasta,       // genome FASTA
        ch_transcripts  // transcript FASTA
        )

        // Constants

        ch_salmon_index_index = ch_salmon_index.index
        ch_salmon_index.index.view { "Index emit: ${it}" }
        ch_salmon_index.versions.view { "Versions emit: ${it}" }

        // Constants
        ch_gtf                    = Channel.value(file(params.gtf))
        ch_alignment_mode_channel = Channel.value(false)
        ch_lib_type_channel       = Channel.value('A')

        // Run quantification
        ch_salmon_quant = SALMON_QUANT(
            ch_trimmed_reads,           // tuple(meta, reads)
            ch_salmon_index_index,      // index
            ch_gtf,                     // gtf
            ch_transcripts,             // transcript fasta
            ch_alignment_mode_channel,  // bool
            ch_lib_type_channel         // string
        )
        // --------------------------------------------------------------------------
        // Combine Salmon quant.sf outputs into a single count matrix
        // --------------------------------------------------------------------------

        ch_salmon_quant_results = SALMON_QUANT.out.results

        log.info "Combining Salmon quantification results..."

        def exprDir = "${params.outdir}/expression"
        new File(exprDir).mkdirs()
        def combinedFilePath = "${exprDir}/salmon_counts_matrix.tsv"

        // Use actual module output
        ch_salmon_quant_results = SALMON_QUANT.out.results

        ch_combined_counts = ch_salmon_quant_results
            .map { meta, resultDir ->
                def sampleId = meta.id
                def quantFile = file("${resultDir}/quant.sf")
                log.info "Quant file found: ${sampleId} → ${quantFile}"
                tuple(sampleId, quantFile)
            }
            .toList()
            .map { collected ->

        def tupleList = collected.flatten().collate(2)
        log.info "Merging ${tupleList.size()} Salmon quant files..."
        tupleList.each { t -> log.info "Tuple validated: ${t[0]} → ${t[1]}" }

        // Validate quant files
        def validTuples = tupleList.findAll { t ->
            def sampleId = t[0]
            def quantFile = file(t[1].toString())
            quantFile.exists()
        }

        if (validTuples.isEmpty()) {
            log.error " No valid quant.sf files found!"
            return tuple(null)
        }
        log.info( "Found ${validTuples.size()} valid quant.sf files." )

        // Parse quant.sf files
        def dataBySample = [:]
        validTuples.each { t ->
            def sampleId = t[0]
            def quantFile = new File(t[1].toString())

            if (!quantFile.exists()) {
                log.warn "quant.sf file missing for ${sampleId}: ${quantFile}"
                return
            }

            def lines = quantFile.readLines()
            if (lines.isEmpty()) {
                log.warn "Empty quant.sf file for ${sampleId}"
                return
            }

            def header = lines[0].split('\t')
            def nameIdx = header.findIndexOf { it == 'Name' }
            def countIdx = header.findIndexOf { it == 'NumReads' }
            if (nameIdx == -1 || countIdx == -1) {
                log.warn "Invalid quant.sf header for ${sampleId}: ${header.join(', ')}"
                return
            }

            def sampleData = [:]
            lines.drop(1).each { line ->
                def cols = line.split('\t')
                if (cols.size() > countIdx)
                    sampleData[cols[nameIdx]] = cols[countIdx]
            }
            dataBySample[sampleId] = sampleData
        }


        if (dataBySample.isEmpty()) {
            log.error " No valid data parsed from quant.sf files!"
            return tuple(null)
        }

        // Merge gene expression data
        def allGenes = dataBySample.values().collectMany { it.keySet() }.unique().sort()
        def headerLine = ['Name'] + dataBySample.keySet()
        def combinedLines = [headerLine.join('\t')]

        allGenes.each { gene ->
            def row = [gene]
            dataBySample.each { sid, vals ->
                row << (vals[gene] ?: '0.0')
            }
            combinedLines << row.join('\t')
        }

        // Write merged matrix
        def combinedFile = new File(combinedFilePath)
        combinedFile.text = combinedLines.join('\n')

        log.info "Combined Salmon expression matrix written: ${combinedFilePath}"
        tuple(combinedFile)
    }

        ch_combined_counts.view { "Written file: ${it}" }



    }

    // --------------------------------------------------------------------------
    // MULTIQC and version collation
    // --------------------------------------------------------------------------
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.html.collect { it[1] })
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect { it[1] })
    ch_versions      = ch_versions.mix(FASTQC.out.versions.first())

    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: "nf_core_rnaseqleo_software_mqc_versions.yml",
            sort: true,
            newLine: true
        ).set { ch_collated_versions }

    ch_multiqc_config        = Channel.fromPath("$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config = params.multiqc_config ?
        Channel.fromPath(params.multiqc_config, checkIfExists: true) : Channel.empty()
    ch_multiqc_logo          = params.multiqc_logo ?
        Channel.fromPath(params.multiqc_logo, checkIfExists: true) : Channel.empty()

    summary_params      = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params))
    ch_multiqc_files    = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: "workflow_summary_mqc.yaml"))

    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)

    ch_methods_description = Channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: "methods_description_mqc.yaml",
            sort: true
        )
    )

    MULTIQC(
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        []
    )

    // --------------------------------------------------------------------------
    // OUTPUT EMITS
    // --------------------------------------------------------------------------
    emit:
    multiqc_report = MULTIQC.out.report.toList()
    versions       = ch_versions
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
