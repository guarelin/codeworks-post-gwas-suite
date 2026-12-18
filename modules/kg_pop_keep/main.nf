// Sample lists per super-population from the 1000 Genomes panel file (sample, pop, super_pop, gender).
process KG_POP_KEEP {
    label 'process_single'
    publishDir "${params.outdir}/1kg_phase3_hg19/samples", mode: params.publish_dir_mode

    input:
        path panel
        val populations

    output:
        path '*.samples', emit: keep

    script:
        """
        for p in ${populations.join(' ')}; do
            awk -v p="\$p" 'NR > 1 && \$3 == p {print \$1}' ${panel} > "\$p.samples"
            [[ -s "\$p.samples" ]] || { echo "no samples for super-population \$p in ${panel}" >&2; exit 1; }
        done
        """

    stub:
        """
        for p in ${populations.join(' ')}; do echo HG00096 > "\$p.samples"; done
        """
}
