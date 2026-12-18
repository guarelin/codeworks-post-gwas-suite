// Signals-only Manhattan plot of one analysis' loci or clumps (kind = 'loci' | 'clumps').
// Optional output: no plot when there is nothing to plot or too many signals to label.
process MAKE_LOCUS_PLOT {
    tag "${analysis}.${kind}"
    label 'process_low'
    publishDir "${params.outdir}/clump/plots", mode: params.publish_dir_mode

    input:
        tuple val(analysis), path(signal_file), path(sumstats_files)
        val kind

    output:
        path "${analysis}.${kind}.png", optional: true

    script:
        """
        make_loci_plot.py \\
            --analysis ${analysis} \\
            --sumstats ${sumstats_files} \\
            --loci ${signal_file} \\
            --out ${analysis}.${kind}.png
        """

    stub:
        """
        touch ${analysis}.${kind}.png
        """
}
