// By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
// At Fiocruz-PE
//
// Substitui 'seqkit head -n N' (avaliação de 12/11/2026): seqkit head pega as N
// PRIMEIRAS reads do FASTQ -- não é amostra aleatória (Nanopore costuma vir na
// ordem de sequenciamento) e um número fixo de reads não diz qual cobertura a
// amostra vai ter (200k reads podem dar 30x numa amostra e 300x em outra).
// rasusa sorteia reads até uma COBERTURA-ALVO (--coverage/--genome-size),
// usando o genome_size por amostra que já existe no ch_gsize do bacflow.nf.
// Suporta gzip de entrada/saída direto (sem precisar de zcat/gzip externos).
process RASUSA {
    tag { sample }
    errorStrategy 'ignore'
    label 'process_low'
    conda "${projectDir}/envs/bacflow-tools"

    input:
    tuple val(sample), path(reads), val(genome_size)

    output:
    tuple val(sample), path("${sample}.downsampled.fastq.gz"), emit: reads

    script:
    """
    rasusa reads --coverage ${params.target_coverage} --genome-size ${genome_size} \
        -o ${sample}.downsampled.fastq.gz ${reads}
    """

    stub:
    """
    touch ${sample}.downsampled.fastq.gz
    """
}
