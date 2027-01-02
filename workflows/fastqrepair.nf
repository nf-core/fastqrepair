/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FQ_LINT                 } from '../modules/nf-core/fq/lint/main'
include { FASTQ_PASSTHROUGH       } from '../modules/local/fastq_passthrough/main'
include { FASTQC                  } from '../modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_BEFORE } from '../modules/nf-core/fastqc/main'
include { MULTIQC                 } from '../modules/nf-core/multiqc/main'
include { GZRT                    } from '../modules/nf-core/gzrt/main'
include { BBMAP_REPAIR            } from '../modules/nf-core/bbmap/repair/main'
include { FASTQ_REPAIR_WIPERTOOLS } from '../subworkflows/local/fastq_repair_wipertools/main'
include { paramsSummaryMap        } from 'plugin/nf-schema'
include { paramsSummaryMultiqc    } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML  } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText  } from '../subworkflows/local/utils_nfcore_fastqrepair_pipeline'
include { isFastqFileEmpty        } from '../subworkflows/local/utils_nfcore_fastqrepair_pipeline'
include { fqLintPassed            } from '../subworkflows/local/utils_nfcore_fastqrepair_pipeline'
include { repairSummaryRow        } from '../subworkflows/local/utils_nfcore_fastqrepair_pipeline'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow FASTQREPAIR {
    take:
    ch_samplesheet // channel: samplesheet read in from --input
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    ch_final = channel.empty()      // channel: repaired fastq files

    //
    // Pre-check the input with fq lint: clean samples skip the repair and are only passed
    // through to the outputs, all the others take the repair path below
    //
    ch_to_repair = ch_samplesheet
    ch_clean = channel.empty()
    ch_lint_status = channel.empty()
    if (!params.skip_fq_lint) {
        FQ_LINT ( ch_samplesheet )

        // fq lint exits with an error on a file with problems, and the task is then ignored (see
        // conf/modules.config) and has no report. A sample without a report, as well as one whose
        // report does not look clean, did not pass and goes through the repair
        ch_lint_status = ch_samplesheet
            .join(FQ_LINT.out.lint, remainder: true)
            .map { meta, fastqs, report ->
                [ meta, fastqs, report != null && fqLintPassed(report.text) ? 'passed' : 'failed' ]
            }

        ch_lint_status
        | branch { _meta, _fastqs, status ->
            clean: status == 'passed'
            to_repair: true }
        | set { ch_lint_branches }

        ch_to_repair = ch_lint_branches.to_repair.map { meta, fastqs, _status -> [ meta, fastqs ] }

        FASTQ_PASSTHROUGH ( ch_lint_branches.clean.map { meta, fastqs, _status -> [ meta, fastqs ] } )
        ch_clean = FASTQ_PASSTHROUGH.out.fastq
    }

    // branch .gz and non gz files
    ch_fastq_ext = channel.empty()
    ch_to_repair
    | branch { _map, fq ->
        gz_files: fq.first().getExtension() == 'gz'
        non_gz_files: true }
    | set { ch_fastq_ext }

    //
    // Recover corrupted gz files
    //
    GZRT (ch_fastq_ext.gz_files)
    ch_versions = ch_versions.mix(GZRT.out.versions.first())

    // Join recovered gz files with non-gz files and filter empty files out
    ch_tobewiped_fastq = channel.empty()
    GZRT.out.recovered
    | concat ( ch_fastq_ext.non_gz_files )
    | filter { meta, fileList -> meta.single_end
        ? fileList instanceof List ? !isFastqFileEmpty(fileList[0]) : !isFastqFileEmpty(fileList)
        : !isFastqFileEmpty(fileList[0]) && !isFastqFileEmpty(fileList[1])}
    | set { ch_tobewiped_fastq }

    // Warn if all the files to be repaired are empty. There are none when all the samples pass fq lint
    ch_to_repair.count()
        .combine(ch_tobewiped_fastq.count())
        .subscribe { to_repair, to_wipe -> if (to_repair > 0 && to_wipe == 0) log.warn "No non-empty FASTQ files found after GZRT. Nothing to repair!" }

    // If ch_tobewiped_fastq has a size < ch_to_repair but > zero, then some files were empty and we need to log.warn them
    ch_to_repair.map { meta, _fastq -> meta.id }
        .collect()
        .set { all_ids }

    // Extract meta.id from ch_subset and collect into a list
    ch_tobewiped_fastq.map { meta, _fastq -> meta.id }
        .collect()
        .set { subset_ids }

    // collect() emits nothing for an empty channel
    all_ids.ifEmpty([]).minus(subset_ids.ifEmpty([])).subscribe{ id_list -> if (id_list.size > 0) log.warn "FASTQ files with the following meta.ids are empty: ${id_list.join(', ')}" }

    //
    // Optional QC of the recovered, not yet repaired, reads. The input files are not used because
    // FastQC fails on truncated gzip files
    //
    if (params.fastqc_before) {
        FASTQC_BEFORE ( ch_tobewiped_fastq )
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC_BEFORE.out.zip.map{ _meta, file -> file })
    }

    //
    // Make fastq compliant and wipe bad characters
    //
    ch_repaired_fastq = channel.empty()
    FASTQ_REPAIR_WIPERTOOLS (ch_tobewiped_fastq)

    FASTQ_REPAIR_WIPERTOOLS.out.wiped_fastq
    | map { meta, fq -> [['id':meta.sample_id, 'single_end':meta.single_end], meta.mate, fq]}
    | branch { item ->
        single_end: item[0].single_end == true
        paired_end: item[0].single_end == false }
    | set { ch_repaired_fastq }

    // Group paired-reads by 'sample_id' and rename keys
    ch_repaired_fastq_paired_end = channel.empty()
    // the mates are sorted by their position in the input: they arrive in task completion order
    ch_repaired_fastq.paired_end
    | groupTuple
    | map { meta, mates, fqs -> [meta, [mates, fqs].transpose().sort { pair -> pair[0] }.collect { pair -> pair[1] }] }
    | set { ch_repaired_fastq_paired_end }

    ch_repaired_fastq_single_end = ch_repaired_fastq.single_end.map { meta, _mate, fq -> [meta, fq] }

    // Settle reads pairing (re-pair, optional)
    //
    ch_bbmap_log = channel.empty()  // channel: repair.sh log of the re-paired samples
    if (!params.skip_bbmap_repair) {
        // Re-pair reads
        BBMAP_REPAIR (ch_repaired_fastq_paired_end)
        ch_bbmap_log = BBMAP_REPAIR.out.log

        ch_repaired_fastq_paired_end_singleton = channel.empty()
        BBMAP_REPAIR.out.repaired
        | concat ( BBMAP_REPAIR.out.singleton )
        | groupTuple
        | map { meta, fq -> [meta, fq.flatten()] }
        | set { ch_repaired_fastq_paired_end_singleton }

        ch_final = ch_repaired_fastq_paired_end_singleton.concat(ch_repaired_fastq_single_end)
    } else {
        ch_final = ch_repaired_fastq_paired_end.concat(ch_repaired_fastq_single_end)
    }

    // Samples that passed fq lint were not repaired, but are part of the output like the others
    // `repaired` tells the two apart in FastQC: only the repaired reads are labelled as `_after`
    ch_fastqc = ch_final.map { meta, fq -> [meta + [repaired: true], fq] }.mix(ch_clean)
    ch_final = ch_final.mix(ch_clean)

    //
    // Assess QC of all fastq files (both single and paired end)
    //
    FASTQC ( ch_fastqc )
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map{ _meta, file -> file })

    //
    // fq lint status of each sample, published and shown in MultiQC
    //
    if (!params.skip_fq_lint) {
        ch_fq_lint_table = ch_lint_status
            .map { meta, _fastqs, status -> "${meta.id}\t${status}\t${status == 'passed' ? 'skipped' : 'run'}" }
            .collectFile(
                name: 'fq_lint_status_mqc.tsv',
                storeDir: "${outdir}/QC/fq_lint",
                seed: [
                    "# id: 'fq_lint_status'",
                    "# section_name: 'fq lint'",
                    "# description: 'Result of the fq lint pre-check of the input files. The repair is skipped for the samples that pass.'",
                    "# format: 'tsv'",
                    "# plot_type: 'table'",
                    "Sample\tfq lint\tRepair",
                ].join("\n"),
                sort: true,
                newLine: true
            )
        ch_multiqc_files = ch_multiqc_files.mix(ch_fq_lint_table)
    }

    //
    // Repair statistics of each repaired sample, published and shown in MultiQC
    //
    ch_repair_summary = FASTQ_REPAIR_WIPERTOOLS.out.report
        .groupTuple()
        .join(ch_bbmap_log, remainder: true)
        .map { row ->
            // there is no log for single-end samples, nor with --skip_bbmap_repair
            def (meta, reports) = row
            def bbmap_log = row.size() > 2 ? row[2] : null
            repairSummaryRow(meta.id, reports.collect { report -> report.text }, bbmap_log?.text)
        }
        .collectFile(
            name: 'fastq_repair_summary_mqc.tsv',
            storeDir: "${outdir}/QC/repair_summary",
            seed: [
                "# id: 'fastq_repair_summary'",
                "# section_name: 'FASTQ repair summary'",
                "# description: 'Reads of each repaired sample, both mates included. Samples that passed fq lint are not repaired and not listed.'",
                "# format: 'tsv'",
                "# plot_type: 'table'",
                "# headers:",
                "#     'Reads in': { description: 'Reads given to FastqWiper, estimated as non-blank lines / 4', format: '{:,.0f}' }",
                "#     'Reads out': { description: 'Reads kept', format: '{:,.0f}' }",
                "#     'Reads dropped': { description: 'Malformed reads discarded by FastqWiper', format: '{:,.0f}' }",
                "#     'Headers fixed': { description: 'Read headers fixed by FastqWiper', format: '{:,.0f}' }",
                "#     'Unpaired removed': { description: 'Reads without a mate, moved to the singleton file by BBMap', format: '{:,.0f}' }",
                "Sample\tReads in\tReads out\tReads dropped\tHeaders fixed\tUnpaired removed",
            ].join("\n"),
            sort: true,
            newLine: true
        )
    ch_multiqc_files = ch_multiqc_files.mix(ch_repair_summary)

    //
    // Samplesheet of the reads in <outdir>/repaired, to be used as --input of a downstream pipeline.
    // The paths follow the names under which the reads are published there. Samples that were
    // dropped because all their reads were empty or unrecoverable have no reads, so they are omitted
    //
    def repaired_dir = "${file(outdir).toUriString()}/repaired"
    ch_final
        .map { meta, _fastqs ->
            meta.single_end
                ? "${meta.id},${repaired_dir}/${meta.id}.fastq.gz,"
                : "${meta.id},${repaired_dir}/${meta.id}_1.fastq.gz,${repaired_dir}/${meta.id}_2.fastq.gz"
        }
        .collectFile(
            name: 'repaired_samplesheet.csv',
            storeDir: outdir,
            seed: "sample,fastq_1,fastq_2",
            sort: true,
            newLine: true
        )

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'fastqrepair_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'fastqrepair'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
