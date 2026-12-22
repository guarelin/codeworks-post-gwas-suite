# post-gwas-suite and the overhaul plan: note for Zach

From Lindsay, Dec 22, 2026. Repo: github.com/guarelin/codeworks-post-gwas-suite (private, personal account).

## What it is

One Nextflow pipeline built for the MinE ALS survival GWAS (Jan 7 deadline) and, ideally, a software paper. It takes a
sheet of sumstats and a sheet of references, harmonises everything to GWAS-SSF on hg38, and runs the analyses that
are switched on. It follows `-actions` CONVENTIONS.md (labels, stubs, schema, nf-schema, scrub-clean, Singularity
image rule, test profile capped at 2 CPU / 6 GB, nf-test `core` on public data). It was started before I had read
the overhaul plan, so it is one repo with several analyses, which conflicts with P4 and the Phase 7 layout.

## How its parts map onto Phase 7

| Suite subworkflow | Phase 7 module / existing repo | State in the suite |
|---|---|---|
| `harmonize` (format conversion, strand-aware liftover to hg38, QC) | A1 `sumstats-munging` | working; checked against Ensembl |
| `clump` (port of plink2-clump @ b50b4d0, process names and bin/ unchanged) + known-loci lookup with provenance (catalog vs curated) and a replication table | plink2-clump (public); A2 `locus-definition`; Phase 3b T2 catalog lookup | working |
| `ldsc` (h2, rg all-pairs or focal vs rest, polyfun fork) | A3 `ldsc` | working; simulated-trait test recovers h2 and rg |
| `magma` (gene + gene-set, user-supplied binary) | A5 `gene-enrichment` | working; see MAGMA licence below |
| references mode (1000G phase 3 → sorted hg38 panels, MAGMA gene locations, MSigDB) | none yet | working |
| planned: Popcorn, SMR, meta (GWAMA), report | A8, A10, Phase 3 GWAMA, A12 | not started |

## Questions for you

1. Should these become the Phase 7 repos (one per module, via `new-pipeline-repo.sh`), or does the suite stay my
   project pipeline and feed code into Phase 7? Happy either way; I'd rather not duplicate the Achilles work.
2. Docker images: I don't have `pennbiobank` access, so images are `guarelin/post-gwas-suite[-ldsc]:0.1.0` for now.
3. MAGMA's licence forbids redistributing the binary, so there is no MAGMA image and CI can't run MAGMA unless it
   downloads the binary from the official source at test time. The test data rule has no stub-only exemption, so
   this needs a decision.
4. Test data: the core test uses `core-sim-sumstats-panel-v1`, `core-1kg-hg38-panel-geno-v1` and
   `ref-gwas-catalog-v1`. These need `usage.csv` rows. The repo-only fixtures (simulated LDSC traits from the panel,
   toy liftover chain, toy MAGMA gene locations; 1.9 MB) are under `tests/data/` (see `tests/README.md`).
5. The known-loci provenance flags and replication lookup may be useful for T2.
