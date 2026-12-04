// By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
// At Fiocruz-PE
process SAMPLE_SUMMARY {
    tag { sample }
    errorStrategy 'ignore'
    label 'process_low'
    conda "${projectDir}/envs/bacflow-tools"
    publishDir { "${params.outdir}/${sample}/qc/dashboard" }, mode: 'copy'

    input:
    tuple val(sample), val(input_type), val(assembler),
          path(quast_pre, stageAs: 'quast_pre'),
          path(quast_post, stageAs: 'quast_post'),
          path(busco_pre, stageAs: 'busco_pre'),
          path(busco_post, stageAs: 'busco_post'),
          path(checkm2_pre, stageAs: 'checkm2_pre'),
          path(checkm2_post, stageAs: 'checkm2_post'),
          path(gtdbtk, stageAs: 'gtdbtk'),
          path(bakta, stageAs: 'bakta'),
          val(organism),
          path(amrfinder_pre, stageAs: 'amrfinder_pre.tsv'),
          path(amrfinder_post, stageAs: 'amrfinder_post.tsv'),
          path(vfdb, stageAs: 'vfdb.tsv')

    output:
    path "${sample}.summary.json", emit: json

    script:
    // Every one of these can legitimately be missing for a sample: BUSCO is
    // off globally with --reference, and CheckM2/GTDB-Tk/Bakta/MATCH_ORGANISM/
    // AMRFinderPlus/abricate all carry errorStrategy 'ignore' (any one of them
    // can fail on a given sample without aborting the run -- see bacflow.nf's
    // remainder:true joins feeding this process, and the Notion bacflow doc's
    // "SAMPLE_SUMMARY quebra quando falta CheckM2" entry for the incident that
    // taught us this). Each flag is conditional so a missing upstream value
    // just omits that argument instead of passing a bogus path/[] to Python.
    def busco_args         = busco_pre      ? "--busco-pre ${busco_pre} --busco-post ${busco_post}" : ""
    def checkm2_args       = checkm2_pre    ? "--checkm2-pre ${checkm2_pre} --checkm2-post ${checkm2_post}" : ""
    def gtdbtk_args         = gtdbtk        ? "--gtdbtk ${gtdbtk}" : ""
    def bakta_args          = bakta         ? "--bakta ${bakta}" : ""
    def organism_args       = organism      ? "--organism \"${organism}\"" : ""
    def amrfinder_pre_args  = amrfinder_pre ? "--amrfinder-pre ${amrfinder_pre}" : ""
    def amrfinder_post_args = amrfinder_post ? "--amrfinder-post ${amrfinder_post}" : ""
    def vfdb_args           = vfdb          ? "--vfdb ${vfdb}" : ""
    """
    summarize_sample.py \
        --sample ${sample} \
        --input-type ${input_type} \
        --assembler ${assembler} \
        --quast-pre ${quast_pre} \
        --quast-post ${quast_post} \
        ${busco_args} \
        ${checkm2_args} \
        ${gtdbtk_args} \
        ${bakta_args} \
        ${organism_args} \
        ${amrfinder_pre_args} \
        ${amrfinder_post_args} \
        ${vfdb_args} \
        --out ${sample}.summary.json
    """

    stub:
    """
    echo '{"sample": "${sample}", "stub": true}' > ${sample}.summary.json
    """
}

process DASHBOARD {
    tag 'dashboard'
    label 'process_low'
    conda "${projectDir}/envs/bacflow-tools"
    publishDir { "${params.outdir}" }, mode: 'copy'

    input:
    path summaries
    val run_commit
    val nextflow_version
    val outdir_abs
    path multiqc_plots, stageAs: 'multiqc_plots'

    output:
    path "dashboard.html"

    script:
    // execution_trace.txt is written by Nextflow itself (top-level trace{}
    // block in nextflow.config), not staged as a channel input -- read
    // straight from outdir_abs. Missing on a run without the trace block
    // enabled (e.g. an older config); generate_dashboard.py handles that
    // (--trace is optional, section just doesn't render).
    //
    // multiqc_plots comes from MULTIQC.out.plots (bacflow.nf: multiqc --export),
    // which makes DASHBOARD wait for MULTIQC to finish -- intentional. It's a
    // directory of flat PNGs, one per MultiQC plot, embedded directly as <img>
    // tags (base64) rather than linking to multiqc_report.html, per João's
    // "copiado mesmo" request. Replaces an earlier attempt that embedded the
    // whole interactive multiqc_report.html in an iframe: some charts didn't
    // render for João ("o gráfico ficou todo branco", then some still missing
    // after the blob-URL fix) -- exporting each plot as its own static image
    // sidesteps whatever in MultiQC's own JS/lazy-loading was dropping them.
    """
    generate_dashboard.py \
        --summary-dir . \
        --out dashboard.html \
        --run-commit "${run_commit}" \
        --nextflow-version "${nextflow_version}" \
        --trace "${outdir_abs}/pipeline_info/execution_trace.txt" \
        --multiqc-plots-dir multiqc_plots
    """

    stub:
    """
    touch dashboard.html
    """
}
