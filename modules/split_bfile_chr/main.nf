// One chromosome of a whole-genome PLINK bfile (e.g. MAGMA's g1000), for per-chromosome liftover and sorting.
// No output when the chromosome isn't in the panel.
process SPLIT_BFILE_CHR {
    tag "${key}.${chr}"
    label 'process_low'

    input:
        tuple val(key), val(name), val(chr), path(bfile)   // bfile = [bed, bim, fam]

    output:
        tuple val(key), val(chr), path("split/${name}.chr${chr}.{bed,bim,fam}"), optional: true, emit: bfile

    script:
        def prefix = bfile[0].toString().tokenize('/')[-1].replaceAll(/\.bed$/, '')
        """
        mkdir -p split
        if awk -v c='${chr}' '{x = \$1; sub(/^chr/, "", x)} x == c {found = 1; exit} END {exit !found}' ${prefix}.bim; then
            plink2 --bfile ${prefix} --chr ${chr} \\
                --threads ${task.cpus} --memory ${task.memory.toMega()} \\
                --make-bed --out split/${name}.chr${chr}
        else
            echo "chromosome ${chr} not in ${prefix}.bim; skipped"
        fi
        """

    stub:
        """
        mkdir -p split && touch split/${name}.chr${chr}.bed split/${name}.chr${chr}.bim split/${name}.chr${chr}.fam
        """
}
