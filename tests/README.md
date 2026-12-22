# Tests

| Layer | Command | Runs in CI |
|---|---|---|
| Python helpers | `pytest tests/bin` | every PR |
| Pipeline test, `core` tag | `nf-test test --tag core` (MAGMA steps only with `MAGMA_BINARY` set) | every PR |
| Stub run | `nextflow run . -profile test -stub-run --outdir /tmp/stub` | every PR |

## Test data feasibility (OVERHAUL_PLAN §7a)

| Item | Value |
|---|---|
| Datasets | Shared release assets of `pmbb-nf-toolkit-test-data`: `CORE_SIM_SUMSTATS_PANEL` (EUR_qt1, AFR_bt2), `CORE_1KG_HG38_PANEL_GENO` (LD panel), `REF_GWAS_CATALOG` (panel slice). In-repo (`tests/data/`, 1.9 MB, this pipeline only): two traits simulated on the panel with known h2/rg (`make_sim_sumstats.py`), a toy hg19 jck_cox file + toy chain + toy .bim (liftover edge cases), toy MAGMA gene locations and GMT, a 1-locus curated list, a copy of the 1000G release index page |
| Source and licence | 1000 Genomes 30x NYGC (IGSR open); simulated sumstats (no real or PMBB-derived values); GWAS Catalog (EMBL-EBI terms); toy files written for these tests |
| Size | about 60 MB downloaded + 1.9 MB in repo |
| CI runtime | `core` about 2 min locally with Docker |
| §7a option used | 1 (public subset, reused) + 2 (toy references built from it) |
| Gap | MAGMA can't be redistributed, so CI runs it only if the binary is fetched from the official source at test time (open question). |
