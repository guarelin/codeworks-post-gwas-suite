// Sample sexes from the 1000 Genomes panel file (gender column) for plink2 --update-sex: needed to import chrX.
process KG_SEX_FILE {
    label 'process_single'

    input:
        path panel

    output:
        path 'samples.sex', emit: sex

    script:
        """
        awk 'BEGIN {OFS="\\t"; print "#IID", "SEX"} NR > 1 {print \$1, (\$4 == "male" ? 1 : (\$4 == "female" ? 2 : 0))}' ${panel} > samples.sex
        """

    stub:
        """
        printf '#IID\\tSEX\\nHG00096\\t1\\n' > samples.sex
        """
}
