# Provenance of ported code

| Suite part | Source | Commit | Notes |
|---|---|---|---|
| `subworkflows/clump`, `modules/{make_clump_chr_input,make_min_p_table,call_plink_clump,compute_ld_for_clump_snps,merge_clump_results,compile_results,make_locus_plot,download_gwas_catalog,split_gwas_catalog_rows,lookup_clumps_in_catalog}`, `bin/{make_clump_input_by_chr,make_min_p_table,merge_clump_results,compile_results,make_loci_plot,make_snplist_from_clumps,split_gwas_catalog_rows,lookup_clumps_in_catalog}.py` | [pmbb-nf-toolkit-plink2-clump](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-clump) | `b50b4d05b2b2cfe602a62c8e5ddea12c391302c4` (v1.0.0 + DOI) | Process names, bin scripts and the Output/LD/Results layout kept. Changes: publishDir under `clump/`; sumstats columns fixed to GWAS-SSF (input is HARMONIZE output); LD panel from the reference sheet per ancestry; runs in `pennbiobank/plink2-clump:1.0.0`. |
| `bin/ldsc_*.py`, `subworkflows/ldsc` | `geno_pheno_workbench/LDSC_FAMILY` + PMBB polyfun fork | polyfun `6b13348836dfde843089a659e92e929c42bfb8f3` | Rewritten, not copied: single merged reference instead of per-chr stubs; reference-agnostic SNP matching. |
| `bin/liftover_sumstats.py` | Lindsay's Snakemake liftover | n/a | Rewritten with the fixes in CLAUDE.md (BED6 `[P-1, P)`, strand-aware). |
