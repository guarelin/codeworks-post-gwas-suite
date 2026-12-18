#!/bin/sh
# Image smoke test: every tool the LDSC processes call and every package bin/ldsc_*.py imports.
set -eu
ps --version >/dev/null
bash --version >/dev/null
python --version
plink2 --version
python "$POLYFUN/ldsc.py" -h >/dev/null
python "$POLYFUN/compute_ldscores.py" -h >/dev/null
python -c "import numpy, pandas, scipy, pyarrow, bitarray, tqdm, sklearn"
echo "smoke ok"
