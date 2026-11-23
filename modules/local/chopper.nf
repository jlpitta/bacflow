// By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
// At Fiocruz-PE
//
// Substitui o NanoFilt (avaliação de 12/11/2026): chopper é o sucessor oficial,
// do mesmo autor (Wouter De Coster), reescrito em Rust -- NanoFilt não recebe
// mais atualizações. Mesma semântica de filtro (-q qualidade mínima, -l
// comprimento mínimo), múltiplas threads nativamente (NanoFilt é single-thread).
//
// Env isolado (bacflow-chopper), não bacflow-tools: o build do chopper no
// bioconda exige libzlib>=1.3.2, e bwa/flye/quast (já em bacflow-tools)
// seguram zlib na família 1.2.x -- mesmo tipo de conflito que já levou
// medaka/checkm2 pra envs próprios neste projeto (ver README, Installation).
process CHOPPER {
    tag { sample }
    errorStrategy 'ignore'
    label 'process_low'
    conda "${projectDir}/envs/bacflow-chopper"
    publishDir { "${params.outdir}/${sample}/qc/chopper" }, mode: 'copy'

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}.filtered.fastq.gz"), emit: reads

    script:
    """
    zcat ${reads} | chopper -q ${params.min_quality} -l ${params.min_length} -t ${task.cpus} \
        | gzip > ${sample}.filtered.fastq.gz
    """

    stub:
    """
    touch ${sample}.filtered.fastq.gz
    """
}
