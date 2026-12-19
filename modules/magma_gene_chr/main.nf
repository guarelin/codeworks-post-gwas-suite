// Per (analysis, chromosome): match the sumstats to the panel (bin/magma_pvals.py) and run the MAGMA gene analysis
// for the genes on this chromosome (--batch <chr> chr), with the panel genotypes as the LD reference.
process MAGMA_GENE_CHR {
    tag "${meta.analysis}.${chr}"
    label 'process_medium'

    input:
        tuple val(meta), path(sumstats), val(chr), path(bfile), path(annot)
        path magma_bin, stageAs: 'magma_bin/*'

    output:
        tuple val(meta), path("results.batch${chr}_chr.genes.out"), path("results.batch${chr}_chr.genes.raw"), emit: batch
        tuple val(meta), path("${meta.analysis}.${chr}.magma_pvals.json"), emit: report

    script:
        // MAGMA may not be redistributed, so the user's own binary (--magma_binary) is staged and copied in
        def prefix = bfile[0].toString().tokenize('/')[-1].replaceAll(/\.bed$/, '')
        def n_col = (meta.trait_type == 'survival' && params.survival_n == 'events') ? 'n_events' : 'n'
        """
        cp ${magma_bin} ./magma && chmod u+x ./magma
        # MAGMA only accepts bare chromosome codes: a rewritten .bim next to links to the genotypes (no genotype copy)
        ln -s ${prefix}.bed ref.bed && ln -s ${prefix}.fam ref.fam
        awk 'BEGIN {OFS = "\\t"} {sub(/^chr/, "", \$1); print}' ${prefix}.bim > ref.bim
        magma_pvals.py --sumstats ${sumstats} --bim ref.bim --chr ${chr} --n-col ${n_col} \\
            --out pvals.txt --report ${meta.analysis}.${chr}.magma_pvals.json
        if [[ \$(wc -l < pvals.txt) -gt 1 ]]; then
            ./magma --bfile ref --pval pvals.txt ncol=N --gene-annot ${annot} --batch ${chr} chr --out results
        fi
        # chromosomes with no matched SNPs or no genes still need (empty) batch files for the merge
        touch results.batch${chr}_chr.genes.out results.batch${chr}_chr.genes.raw
        """

    stub:
        """
        touch results.batch${chr}_chr.genes.out results.batch${chr}_chr.genes.raw
        echo '{}' > ${meta.analysis}.${chr}.magma_pvals.json
        """
}
