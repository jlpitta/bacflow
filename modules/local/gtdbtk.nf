// By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
// At Fiocruz-PE
process GTDBTK {
    tag { sample }
    errorStrategy 'ignore'
    label 'process_medium'
    conda "${projectDir}/envs/bacflow-gtdbtk"
    publishDir { "${params.outdir}/${sample}/taxonomy/gtdbtk" }, mode: 'copy'

    input:
    tuple val(sample), path(assembly)

    output:
    tuple val(sample), path("gtdbtk_output"), emit: report

    script:
    """
    export GTDBTK_DATA_PATH="${params.gtdbtk_db}"
    gtdbtk classify_wf \
        --genome_dir . \
        --out_dir gtdbtk_output \
        --extension fasta \
        --prefix ${sample} \
        --cpus ${task.cpus}
    """

    stub:
    """
    mkdir -p gtdbtk_output
    touch gtdbtk_output/${sample}.bac120.summary.tsv
    """
}

// ── GTDB-Tk em lotes (avaliação de 12/11/2026, --gtdbtk_batch) ────────────────
// classify_wf paga um custo fixo alto (carregar a base de ~94GB + pplacer) em
// TODA chamada, não importa o tamanho do genoma -- rodar uma vez por amostra
// (processo GTDBTK acima) repete esse custo N vezes. Agrupando várias
// montagens numa chamada só (--genome_dir com N genomas), o custo fixo é pago
// uma vez por lote em vez de uma vez por amostra -- maior ganho de
// performance identificado na avaliação, já que GTDB-Tk é o processo mais
// pesado do pipeline de longe.
//
// GTDBTK_BATCH simlinka cada montagem do lote para "<sample>.fasta" dentro de
// um genome_dir próprio -- garante que a coluna user_genome do summary.tsv
// combinado saia exatamente igual ao nome da amostra (independente do nome
// real do arquivo de entrada, ex: "<sample>.reoriented.fasta" pós-dnaapler),
// o que SPLIT_GTDBTK depois usa pra separar o resultado de volta por amostra.
process GTDBTK_BATCH {
    tag { "lote de ${samples.size()} amostras" }
    errorStrategy 'ignore'
    label 'process_medium'
    conda "${projectDir}/envs/bacflow-gtdbtk"
    // saída completa do lote (alinhamentos, classify/, logs) -- o resumo por
    // amostra é publicado pelo SPLIT_GTDBTK em results/<amostra>/. Nome do
    // lote = primeira amostra + tamanho (lotes são determinísticos, ver
    // deterministic_batches() em bacflow.nf).
    publishDir { "${params.outdir}/batches/gtdbtk/lote_${samples[0]}_${samples.size()}amostras" }, mode: 'copy'

    input:
    tuple val(samples), path(assemblies)

    output:
    tuple val(samples), path("gtdbtk_batch_output"), emit: report

    script:
    def links = [samples, assemblies].transpose()
        .collect { s, a -> "ln -sf \"\$(readlink -f ${a})\" genome_dir/${s}.fasta" }
        .join('\n    ')
    """
    mkdir -p genome_dir
    ${links}
    export GTDBTK_DATA_PATH="${params.gtdbtk_db}"
    gtdbtk classify_wf \
        --genome_dir genome_dir \
        --out_dir gtdbtk_batch_output \
        --extension fasta \
        --prefix batch \
        --cpus ${task.cpus}
    """

    stub:
    """
    mkdir -p gtdbtk_batch_output genome_dir
    touch gtdbtk_batch_output/batch.bac120.summary.tsv
    """
}

// Separa o summary.tsv combinado do lote de volta em um arquivo por amostra
// (<sample>.bac120.summary.tsv dentro de <sample>_gtdbtk/), no mesmo formato
// que MATCH_ORGANISM (modules/local/amrfinder.nf) já espera -- assim o resto
// do pipeline não precisa saber se o GTDB-Tk rodou em modo batch ou não. Ver
// bin/split_gtdbtk_batch.py.
// Publicação em results/ (30/11/2026): publishDir não faz fan-out de um
// output de lote em uma pasta por amostra, então o script monta uma árvore
// publish/<amostra>/taxonomy/gtdbtk/gtdbtk_output/<amostra>.bac120.summary.tsv
// -- mesmo caminho do GTDBTK por amostra -- e o publishDir copia só esses
// ARQUIVOS (nunca diretórios: publicar um diretório por cima de
// results/<amostra>/ substituiria o que os outros processos já gravaram lá),
// tirando o prefixo publish/. O split_output/ continua sendo o que flui pra
// MATCH_ORGANISM/SAMPLE_SUMMARY/dashboard (RUN_GTDBTK em bacflow.nf).
// A saída completa do lote (alinhamentos, classify/, logs) é publicada pelo
// GTDBTK_BATCH em results/batches/gtdbtk/.
process SPLIT_GTDBTK {
    tag { "lote de ${samples.size()} amostras" }
    errorStrategy 'ignore'
    label 'process_low'
    conda "${projectDir}/envs/bacflow-tools"
    publishDir "${params.outdir}", mode: 'copy',
        saveAs: { fn -> fn.startsWith('publish/') ? fn.substring('publish/'.length()) : null }

    input:
    tuple val(samples), path(gtdbtk_batch_output)

    output:
    tuple val(samples), path("split_output"), emit: split
    path("publish/**"), emit: published

    script:
    def sample_args = samples.join(' ')
    """
    split_gtdbtk_batch.py --batch-dir ${gtdbtk_batch_output} --samples ${sample_args} --out split_output
    for s in ${sample_args}; do
        mkdir -p "publish/\${s}/taxonomy/gtdbtk/gtdbtk_output"
        cp "split_output/\${s}_gtdbtk/\${s}.bac120.summary.tsv" "publish/\${s}/taxonomy/gtdbtk/gtdbtk_output/"
    done
    """

    stub:
    def stub_sample_args = samples.join(' ')
    """
    mkdir -p split_output
    for s in ${stub_sample_args}; do
        mkdir -p "split_output/\${s}_gtdbtk" "publish/\${s}/taxonomy/gtdbtk/gtdbtk_output"
        touch "split_output/\${s}_gtdbtk/\${s}.bac120.summary.tsv" "publish/\${s}/taxonomy/gtdbtk/gtdbtk_output/\${s}.bac120.summary.tsv"
    done
    """
}
