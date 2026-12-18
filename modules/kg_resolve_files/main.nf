// List the release's per-chromosome genotype VCFs from the server index (bin/kg_resolve_files.py).
process KG_RESOLVE_FILES {
    label 'process_single'

    input:
        val chromosomes        // list of chromosome names
        path index_html        // local copy of the index, or NO_FILE_INDEX to fetch params.kg_base_url

    output:
        path 'kg_files.tsv', emit: files

    script:
        def local = index_html.name.startsWith('NO_FILE') ? '' : "--index-html ${index_html}"
        """
        kg_resolve_files.py --base-url '${params.kg_base_url}' ${local} --chromosomes ${chromosomes.join(',')} --out kg_files.tsv
        """

    stub:
        def rows = chromosomes.collect { c ->
            def f = "ALL.chr${c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
            "${c}\\t${f}\\t${params.kg_base_url}${f}\\t${params.kg_base_url}${f}.tbi"
        }.join('\\n')
        """
        printf 'chr\\tfile\\turl\\ttbi_url\\n${rows}\\n' > kg_files.tsv
        """
}
