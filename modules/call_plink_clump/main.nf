// plink2 --clump on one (analysis, chromosome).
process CALL_PLINK_CLUMP {
    tag "${analysis}.${chr}"
    label 'process_low'
    publishDir "${params.outdir}/clump/Output", mode: params.publish_dir_mode, pattern: "*.{clumps,log}"

    input:
        tuple val(analysis), val(chr), path(sumstats), path(extract_file), val(ld_format), path(ld_files)

    output:
        tuple val(analysis), val(chr), path("${analysis}.${chr}.clumps"), path(extract_file), emit: clumps
        tuple val(analysis), val(chr), path("${analysis}.${chr}.log"), emit: log

    script:
        def prefix = ld_files[0].baseName
        def mem = Math.max(1024, (task.memory ? task.memory.toMega() : 4096) - 512)
        """
        plink2 \\
            --${ld_format} ${prefix} \\
            --chr ${chr} \\
            --clump ${sumstats} ${ld_format == 'pfile' ? '--clump-unphased' : ''} \\
            --clump-p1 ${params.clump_p1} \\
            --clump-p2 ${params.clump_p2} \\
            --clump-r2 ${params.clump_r2} \\
            --clump-kb ${params.clump_kb} \\
            --extract range ${extract_file} \\
            --output-chr 26 \\
            --threads ${task.cpus} \\
            --memory ${mem} \\
            --out ${analysis}.${chr}
        # plink2 writes no .clumps file when nothing passes --clump-p1 after extraction
        touch ${analysis}.${chr}.clumps
        """

    stub:
        """
        touch ${analysis}.${chr}.clumps
        touch ${analysis}.${chr}.log
        """
}
