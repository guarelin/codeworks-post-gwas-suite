#!/bin/sh
# Image smoke test: the MAGMA binary runs, and the packages bin/magma_*.py import.
set -eu
ps --version >/dev/null
bash --version >/dev/null
python --version
magma 2>&1 | grep -qi 'magma'
python -c "import pandas, numpy"
echo "smoke ok"
