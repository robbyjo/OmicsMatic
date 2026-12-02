# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Check or explicitly synchronize the eight maintained sources with packaged resources."""
import argparse
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
DESTINATION=ROOT/'src/main/resources/org/jlinalg/omics/minfi140'
RESOURCES=('prepare_runtime.py','prepare_runtime.R','preprocess.py','preprocess.R',
    'RUNTIME-BASE.json','REFERENCES.json','REFERENCE-GCS.json','README.md')


def synchronize(write=False):
    if write:DESTINATION.mkdir(parents=True,exist_ok=True)
    for name in RESOURCES:
        source=HERE/name;target=DESTINATION/name
        if source.is_symlink() or not source.is_file():raise ValueError('Regular authoritative source required: '+name)
        if target.is_symlink():raise ValueError('Never overwrite a packaged source link: '+name)
        raw=source.read_bytes()
        if write:target.write_bytes(raw)
        if not target.is_file() or target.read_bytes()!=raw:raise ValueError('Packaged source differs: '+name+'; review tools/literature/minfi140 and explicitly run sync_resources.py --write')
    return len(RESOURCES)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check',action='store_true');mode.add_argument('--write',action='store_true');args=parser.parse_args()
    try:print('PASS '+str(synchronize(args.write))+' byte-identical maintained/package sources')
    except Exception as failure:print('FAIL2: '+str(failure),file=sys.stderr);sys.exit(2)
