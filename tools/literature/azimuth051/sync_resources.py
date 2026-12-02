# SPDX-License-Identifier: GPL-3.0-or-later
"""Synchronize ordinary workflow resources; never rewrite an installed runtime."""
import argparse
from pathlib import Path
import shutil

NAMES=['map.R','workflow.py','bind_runtime.py','prepare_runtime.R','resume_runtime.R',
       'prepare_queries.R','marker_snapshot.py','REFERENCES.json','README.md']
parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--check',action='store_true');args=parser.parse_args()
source=Path(__file__).resolve().parent
target=source.parents[2]/'src/main/resources/org/jlinalg/omics/azimuth051'
if not args.check:target.mkdir(parents=True,exist_ok=True)
for name in NAMES:
    if args.check:
        if (source/name).read_bytes()!=(target/name).read_bytes():raise SystemExit('FAIL2: source/resource differs: '+name)
    else:shutil.copyfile(source/name,target/name)
print('PASS_COMPLETE_NINE_ORDINARY_AZIMUTH_RESOURCES')
