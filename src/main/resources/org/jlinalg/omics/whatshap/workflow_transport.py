#!/usr/bin/env python3
"""Whole-VCF original PySAM transport and exact prerequisite load probe only."""
import argparse
import errno
import importlib.metadata
import json
import platform
import sys


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('operation', choices=['probe', 'index'])
    p.add_argument('--input')
    p.add_argument('--output')
    a = p.parse_args()
    if a.operation == 'probe':
        try:
            import whatshap.core, pysam, numpy, scipy, networkx, Bio, pyfaidx, xopen, pulp
        except (ImportError, OSError) as error:
            detail=str(error).lower()
            if getattr(error, 'errno', None)==errno.ENOMEM or any(s in detail for s in ['cannot allocate memory', 'failed to map segment', 'out of memory']):
                print(json.dumps(dict(status='FAIL2_RUNTIME_LOAD_CAPACITY_FAILURE', cause=str(error))))
                return 2
            print(json.dumps(dict(status='SKIP3_MISSING_HOST_LOAD_PREREQUISITE', cause=str(error))))
            return 3
        names = ['whatshap', 'numpy', 'scipy', 'pysam', 'pyfaidx', 'networkx', 'biopython',
                 'xopen', 'pulp', 'isal', 'zlib-ng', 'packaging', 'setuptools', 'importlib-metadata', 'zipp']
        print(json.dumps(dict(status='LOADED_ORIGINAL_RUNTIME_PREREQUISITES',
            python_version=platform.python_version(), implementation=platform.python_implementation(),
            prefix=sys.prefix, versions={n: importlib.metadata.version(n) for n in names})))
        return 0
    if not a.input or not a.output:
        p.error('index requires complete plain input and NEW output paths')
    import pysam
    pysam.tabix_compress(a.input, a.output, force=False)
    pysam.tabix_index(a.output, preset='vcf', force=False)
    print(json.dumps(dict(status='COMPLETE_ORIGINAL_PYSAM_BGZF_TABIX_TRANSPORT')))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
