// By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
// At Fiocruz-PE
process CHECKM2 {
    tag { sample }
    errorStrategy 'ignore'
    label 'process_medium'
    conda "${projectDir}/envs/bacflow-checkm2"
    publishDir { "${params.outdir}/${sample}/qc/checkm2" }, mode: 'copy'

    input:
    tuple val(sample), path(assembly)

    output:
    tuple val(sample), path("checkm2_output"), emit: report

    script:
    // checkm2 predict can exit != 0 even after writing a complete
    // quality_report.tsv -- a race condition in the stdlib multiprocessing
    // tmpdir cleanup (OSError: Device or resource busy on a pymp-* dir),
    // not a real failure (confirmed on Projeto Ivano, job 46070, job
    // 45167). Without errorStrategy this used to abort the whole session;
    // with it alone, a sample could crash BEFORE quality_report.tsv was
    // even written (job 46070, 06/10, worse variant) -- so this checks
    // the real output first and only falls through to errorStrategy
    // 'ignore' (below) for a genuine failure.
    """
    set +e
    checkm2 predict \
        --input ${assembly} \
        --output-directory checkm2_output \
        --database_path ${params.checkm2_db} \
        --threads ${task.cpus} \
        -x fasta
    exit_code=\$?
    if [ \$exit_code -ne 0 ] && [ -s checkm2_output/quality_report.tsv ]; then
        echo "CheckM2 exited \$exit_code but quality_report.tsv was written -- likely the tmpdir-cleanup race condition (OSError: Device or resource busy), not a real failure. Treating as success." >&2
        exit_code=0
    fi
    exit \$exit_code
    """

    stub:
    """
    mkdir -p checkm2_output
    touch checkm2_output/quality_report.tsv
    """
}

process CHECKM2_PREPOLISH {
    tag { sample }
    errorStrategy 'ignore'
    label 'process_medium'
    conda "${projectDir}/envs/bacflow-checkm2"
    publishDir { "${params.outdir}/${sample}/qc/checkm2_prepolish" }, mode: 'copy'

    input:
    tuple val(sample), path(assembly)

    output:
    tuple val(sample), path("checkm2_output"), emit: report

    script:
    // see CHECKM2 above for why this checks exit code against the real output
    """
    set +e
    checkm2 predict \
        --input ${assembly} \
        --output-directory checkm2_output \
        --database_path ${params.checkm2_db} \
        --threads ${task.cpus} \
        -x fasta
    exit_code=\$?
    if [ \$exit_code -ne 0 ] && [ -s checkm2_output/quality_report.tsv ]; then
        echo "CheckM2 exited \$exit_code but quality_report.tsv was written -- likely the tmpdir-cleanup race condition (OSError: Device or resource busy), not a real failure. Treating as success." >&2
        exit_code=0
    fi
    exit \$exit_code
    """

    stub:
    """
    mkdir -p checkm2_output
    touch checkm2_output/quality_report.tsv
    """
}

process CHECKM2_POSTPOLISH {
    tag { sample }
    errorStrategy 'ignore'
    label 'process_medium'
    conda "${projectDir}/envs/bacflow-checkm2"
    publishDir { "${params.outdir}/${sample}/qc/checkm2_postpolish" }, mode: 'copy'

    input:
    tuple val(sample), path(assembly)

    output:
    tuple val(sample), path("checkm2_output"), emit: report

    script:
    // see CHECKM2 above for why this checks exit code against the real output
    """
    set +e
    checkm2 predict \
        --input ${assembly} \
        --output-directory checkm2_output \
        --database_path ${params.checkm2_db} \
        --threads ${task.cpus} \
        -x fasta
    exit_code=\$?
    if [ \$exit_code -ne 0 ] && [ -s checkm2_output/quality_report.tsv ]; then
        echo "CheckM2 exited \$exit_code but quality_report.tsv was written -- likely the tmpdir-cleanup race condition (OSError: Device or resource busy), not a real failure. Treating as success." >&2
        exit_code=0
    fi
    exit \$exit_code
    """

    stub:
    """
    mkdir -p checkm2_output
    touch checkm2_output/quality_report.tsv
    """
}
