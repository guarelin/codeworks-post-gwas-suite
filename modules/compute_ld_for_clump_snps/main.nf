// Unphased r2 between each clump lead variant and its neighbours (within clump_kb, r2 >= clump_r2).
process COMPUTE_LD_FOR_CLUMP_SNPS {
    tag "${analysis}.${chr}"
    label 'process_low'
    publishDir "${params.outdir}/clump/LD", mode: params.publish_dir_mode

    input:
        tuple val(analysis), val(chr), path(clumps), val(ld_format), path(ld_files)

    output:
        tuple val(analysis), val(chr), path("${analysis}.${chr}.vcor"), optional: true

    script:
        def prefix = ld_files[0].baseName
        def mem = Math.max(1024, (task.memory ? task.memory.toMega() : 4096) - 512)
        """
        if [ ! -s ${clumps} ]; then echo "no clumps on chromosome ${chr}"; exit 0; fi
        make_snplist_from_clumps.py --clumps ${clumps}

        plink2 --r2-unphased \\
            --${ld_format} ${prefix} \\
            --chr ${chr} \\
            --ld-snp-list clump_lead_snps.txt \\
            --ld-window-kb ${params.clump_kb} \\
            --ld-window-r2 ${params.clump_r2} \\
            --output-chr 26 \\
            --threads ${task.cpus} \\
            --memory ${mem} \\
            --out ${analysis}.${chr}
        """

    stub:
        """
        touch ${analysis}.${chr}.vcor
        """
}
