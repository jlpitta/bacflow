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

// ── CheckM2 em lotes (--checkm2_batch, mesmo padrão do GTDB-Tk em lotes em
// modules/local/gtdbtk.nf) ──────────────────────────────────────────────────
// checkm2 predict aceita múltiplos arquivos em --input nativamente (ao
// contrário do GTDB-Tk, que precisa de um genome_dir) -- um lote de N
// genomas sai num quality_report.tsv combinado, uma linha por genoma (coluna
// Name = nome do arquivo sem extensão). Ganho absoluto menor que o do
// GTDB-Tk (banco DIAMOND ~2.9GB vs ~94GB), mas o custo fixo de carregar o
// banco por chamada ainda existe -- mesmo padrão arquitetural por
// consistência. Symlink pra "<sample>.fasta" (não o nome real do arquivo,
// ex: pós-dnaapler) garante que a coluna Name saia exatamente igual ao nome
// da amostra, igual GTDBTK_BATCH faz.
// Compartilhado pelos 3 pontos de chamada (CHECKM2/CHECKM2_PREPOLISH/
// CHECKM2_POSTPOLISH) via RUN_CHECKM2/RUN_CHECKM2_PREPOLISH/
// RUN_CHECKM2_POSTPOLISH em bacflow.nf -- o comando é idêntico nos três
// contextos, só o publishDir do caminho não-batch (por-amostra) difere.
// Sem publishDir aqui: o resultado vai para results/<sample>/qc/checkm2*/
// (mesmo caminho do modo por amostra) pelo SPLIT_CHECKM2 abaixo.
process CHECKM2_BATCH {
    tag { "lote de ${samples.size()} amostras" }
    errorStrategy 'ignore'
    label 'process_medium'
    conda "${projectDir}/envs/bacflow-checkm2"

    input:
    tuple val(samples), path(assemblies)

    output:
    tuple val(samples), path("checkm2_batch_output"), emit: report

    script:
    def links = [samples, assemblies].transpose()
        .collect { s, a -> "ln -sf \"\$(readlink -f ${a})\" genome_dir/${s}.fasta" }
        .join('\n    ')
    // see CHECKM2 above for why this checks exit code against the real output
    """
    mkdir -p genome_dir
    ${links}
    set +e
    checkm2 predict \
        --input genome_dir/*.fasta \
        --output-directory checkm2_batch_output \
        --database_path ${params.checkm2_db} \
        --threads ${task.cpus} \
        -x fasta
    exit_code=\$?
    if [ \$exit_code -ne 0 ] && [ -s checkm2_batch_output/quality_report.tsv ]; then
        echo "CheckM2 exited \$exit_code but quality_report.tsv was written -- likely the tmpdir-cleanup race condition (OSError: Device or resource busy), not a real failure. Treating as success." >&2
        exit_code=0
    fi
    exit \$exit_code
    """

    stub:
    def stub_links = [samples, assemblies].transpose()
        .collect { s, a -> "touch genome_dir/${s}.fasta" }
        .join('\n    ')
    """
    mkdir -p genome_dir checkm2_batch_output
    ${stub_links}
    touch checkm2_batch_output/quality_report.tsv
    """
}

// Separa o quality_report.tsv combinado do lote de volta em um arquivo por
// amostra (quality_report.tsv dentro de <sample>_checkm2/), no mesmo formato
// que bin/summarize_sample.py (parse_checkm2()) já espera -- assim o resto
// do pipeline não precisa saber se o CheckM2 rodou em modo batch ou não.
// Ver bin/split_checkm2_batch.py. Mesmo padrão do SPLIT_GTDBTK em
// modules/local/gtdbtk.nf, adaptado: CheckM2 usa "Name" (coluna 1) como
// chave em vez de "user_genome" do GTDB-Tk, e só tem um summary (sem
// distinção bac120/ar53).
// Publicação em results/ (30/11/2026): mesmo esquema do SPLIT_GTDBTK -- o
// script monta publish/<amostra>/qc/<subdir>/checkm2_output/quality_report.tsv
// (mesmo caminho dos processos por amostra) e o publishDir copia só esses
// arquivos, tirando o prefixo publish/. subdir diz de qual dos 3 contextos
// é o lote: checkm2 (Unicycler), checkm2_prepolish ou checkm2_postpolish.
process SPLIT_CHECKM2 {
    tag { "lote de ${samples.size()} amostras" }
    errorStrategy 'ignore'
    label 'process_low'
    conda "${projectDir}/envs/bacflow-tools"
    publishDir "${params.outdir}", mode: 'copy',
        saveAs: { fn -> fn.startsWith('publish/') ? fn.substring('publish/'.length()) : null }

    input:
    tuple val(samples), path(checkm2_batch_output)
    val(subdir)

    output:
    tuple val(samples), path("split_output"), emit: split
    path("publish/**"), emit: published

    script:
    def sample_args = samples.join(' ')
    """
    split_checkm2_batch.py --batch-dir ${checkm2_batch_output} --samples ${sample_args} --out split_output
    for s in ${sample_args}; do
        mkdir -p "publish/\${s}/qc/${subdir}/checkm2_output"
        cp "split_output/\${s}_checkm2/quality_report.tsv" "publish/\${s}/qc/${subdir}/checkm2_output/"
    done
    """

    stub:
    def stub_sample_args = samples.join(' ')
    """
    mkdir -p split_output
    for s in ${stub_sample_args}; do
        mkdir -p "split_output/\${s}_checkm2" "publish/\${s}/qc/${subdir}/checkm2_output"
        touch "split_output/\${s}_checkm2/quality_report.tsv" "publish/\${s}/qc/${subdir}/checkm2_output/quality_report.tsv"
    done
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
