// By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
// At Fiocruz-PE
process MULTIQC {
    label 'process_low'
    conda "${projectDir}/envs/bacflow-tools"
    publishDir { "${params.outdir}/multiqc" }, mode: 'copy'

    input:
    val ready
    val outdir_abs

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_data", emit: data
    path "multiqc_plots", emit: plots

    script:
    // --export: besides the single-file interactive report, also render every
    // plot as a flat PNG/SVG/PDF under multiqc_plots/ -- DASHBOARD (dashboard.nf)
    // embeds the PNGs directly as <img> tags, not the report, per João's
    // "copiado mesmo" request and because some charts in the embedded report
    // didn't render for him even after fixing the iframe (blob-URL fix).
    """
    ln -s ${outdir_abs} outdir_link

    multiqc outdir_link \
        --dirs --dirs-depth -2 \
        --ignore '*busco*' \
        --ignore '*nanocomp*' \
        --export \
        --outdir . \
        --force
    """

    stub:
    """
    touch multiqc_report.html
    mkdir -p multiqc_data
    mkdir -p multiqc_plots/png
    """
}
