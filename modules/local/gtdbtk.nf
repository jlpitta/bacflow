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
// NOTA: sem publishDir de propósito -- o resultado por amostra (split_output/
// <sample>_gtdbtk/<sample>.bac120.summary.tsv) já flui pra MATCH_ORGANISM/
// SAMPLE_SUMMARY/dashboard normalmente (RUN_GTDBTK em bacflow.nf faz o
// flatMap de volta pra tuple(sample, path) avulsa). O que falta -- limitação
// conhecida, não corrigida nesta rodada -- é publicar esses TSVs em
// results/<sample>/taxonomy/gtdbtk/ como o caminho não-batch (GTDBTK) já faz;
// publishDir não fan-out automaticamente um output de lote em vários destinos
// por amostra, e múltiplos lotes publicando sob o mesmo nome colidiriam.
process SPLIT_GTDBTK {
    tag { "lote de ${samples.size()} amostras" }
    errorStrategy 'ignore'
    label 'process_low'
    conda "${projectDir}/envs/bacflow-tools"

    input:
    tuple val(samples), path(gtdbtk_batch_output)

    output:
    tuple val(samples), path("split_output"), emit: split

    script:
    def sample_args = samples.join(' ')
    """
    split_gtdbtk_batch.py --batch-dir ${gtdbtk_batch_output} --samples ${sample_args} --out split_output
    """

    stub:
    def stub_sample_args = samples.join(' ')
    """
    mkdir -p split_output
    for s in ${stub_sample_args}; do mkdir -p "split_output/\${s}_gtdbtk"; touch "split_output/\${s}_gtdbtk/\${s}.bac120.summary.tsv"; done
    """
}
