"""Every bin/ script Nextflow calls must be executable and start with a python3 shebang."""
import glob
import os

BIN = os.path.join(os.path.dirname(__file__), '..', '..', 'bin')
MODULES = {'sumstats_utils.py'}   # imported, not called


def test_bin_scripts_are_executable_with_shebang():
    for path in glob.glob(os.path.join(BIN, '*.py')):
        if os.path.basename(path) in MODULES:
            continue
        assert os.access(path, os.X_OK), f'{path} is not executable (chmod +x)'
        with open(path) as fh:
            assert fh.readline().startswith('#!/usr/bin/env python3'), f'{path} has no python3 shebang'
