// By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
// At Fiocruz-PE
//
// Reorienta contigs CIRCULARES pra sempre começar no mesmo gene de
// referência (dnaA/repA/terL/COG1474), via dnaapler (Bouras et al., JOSS
// 2024, https://github.com/gbouras13/dnaapler) -- padroniza o ponto de
// início entre amostras, importante pra comparação direta (alinhamento,
// filogenômica, pangenoma). Não melhora a montagem em si (não fecha gap,
// não junta fragmento) -- só reorienta o que já fechou em círculo.
//
// dnaapler só decide reorientar um contig com base em achar um gene de
// referência nele via MMseqs2 -- ele não sabe, por conta própria, se
// aquele contig é de fato circular. Em modo GFA ele saberia automaticamente
// (e pularia tudo que não for circular), mas aqui só temos FASTA -- os
// polidores do bacflow (Medaka/Polypolish/NextPolish) não preservam GFA.
// Por isso os dois processos abaixo montam a lista --ignore (contigs NÃO
// circulares) a partir da informação de circularidade que cada montador já
// expõe à sua própria maneira -- assembly_info.txt no Flye, tag
// 'circular=true' no próprio header do FASTA no Unicycler -- antes de
// chamar dnaapler. Sem isso, dnaapler tentaria reorientar um contig
// fragmentado/linear que por acaso tivesse um hit de gene perto da borda,
// criando uma emenda falsa que nunca existiu no genoma real.
process DNAAPLER_FLYE {
    tag { sample }
    errorStrategy 'ignore'
    label 'process_low'
    conda "${projectDir}/envs/bacflow-tools"
    publishDir { "${params.outdir}/${sample}/assembly/dnaapler" }, mode: 'copy'

    input:
    tuple val(sample), path(assembly), path(flye_info)

    output:
    tuple val(sample), path("${sample}.reoriented.fasta"), emit: assembly

    script:
    """
    reorient_circular.py \
        --assembly ${assembly} \
        --mode flye \
        --flye-info ${flye_info} \
        --prefix ${sample} \
        --threads ${task.cpus} \
        --out ${sample}.reoriented.fasta
    """

    stub:
    """
    cp ${assembly} ${sample}.reoriented.fasta
    """
}

process DNAAPLER_UNICYCLER {
    tag { sample }
    errorStrategy 'ignore'
    label 'process_low'
    conda "${projectDir}/envs/bacflow-tools"
    publishDir { "${params.outdir}/${sample}/assembly/dnaapler" }, mode: 'copy'

    input:
    tuple val(sample), path(assembly)

    output:
    tuple val(sample), path("${sample}.reoriented.fasta"), emit: assembly

    script:
    // Sem --flye-info: Unicycler já marca 'circular=true' direto no header
    // do próprio FASTA (unicycler/assembly_graph_segment.py), então
    // reorient_circular.py lê isso sem precisar de um arquivo separado.
    """
    reorient_circular.py \
        --assembly ${assembly} \
        --mode unicycler \
        --prefix ${sample} \
        --threads ${task.cpus} \
        --out ${sample}.reoriented.fasta
    """

    stub:
    """
    cp ${assembly} ${sample}.reoriented.fasta
    """
}
