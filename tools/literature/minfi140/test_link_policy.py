# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic POSIX package-link admission contracts; no upstream runtime is qualified."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
from prepare_runtime import library_inventory, require, write


def check(out):
    if os.name!='posix':
        print('SKIP3: package-link contracts require an allowed existing POSIX host; do not enable local WSL',file=sys.stderr)
        return 3
    out=out.resolve();require(not out.exists() and out.parent.is_dir(),'NEW owned contract output required');out.mkdir(mode=0o700)
    results={}
    def fixture(name,target,declared=None,bad_hash=False,directory=False,missing=False):
        root=out/name;(root/'library/pkg/html').mkdir(parents=True);(root/'metadata').mkdir()
        (root/'library/source.h').write_bytes(b'abc');(root/'outside.h').write_bytes(b'outside')
        if directory:(root/'library/realdir').mkdir()
        (root/'library/pkg/header.h').symlink_to(target,target_is_directory=directory)
        expected=dict(target=declared or target,resolved_inside_setup_image='/work/library/source.h',regular_target=not directory,
            bytes=3,sha256='0'*64 if bad_hash else hashlib.sha256(b'abc').hexdigest())
        write(root/'metadata/LIBRARY-LINKS.json',{} if missing else {'pkg/header.h':expected})
        return root
    root=fixture('contained-relative','../source.h');results['contained-relative']=library_inventory(root)['pkg/header.h']['kind']
    root=out/'synthetic-image-css';(root/'library/pkg/html').mkdir(parents=True);(root/'metadata').mkdir()
    (root/'library/pkg/html/R.css').symlink_to('/usr/local/lib/R/doc/html/R.css')
    write(root/'metadata/LIBRARY-LINKS.json',{'pkg/html/R.css':dict(target='/usr/local/lib/R/doc/html/R.css',
        resolved_inside_setup_image='/usr/local/lib/R/doc/html/R.css',regular_target=True,bytes=3,sha256='0'*64)})
    results['synthetic-image-css-policy-only']=library_inventory(root)['pkg/html/R.css']['kind']
    negatives=[('unsupported-absolute',dict(target='/usr/share/unsupported-R-header')),('relative-escape',dict(target='../../outside.h')),
        ('dangling-relative',dict(target='../missing.h')),('changed-link-literal',dict(target='../source.h',declared='../other.h')),
        ('changed-target-bytes',dict(target='../source.h',bad_hash=True)),('missing-link-census',dict(target='../source.h',missing=True)),
        ('unsupported-directory-link',dict(target='../realdir',directory=True))]
    for name,options in negatives:
        root=fixture(name,**options)
        try:library_inventory(root)
        except Exception as failure:results[name]=dict(rejected=True,error=str(failure))
        else:raise AssertionError('Invalid link admitted: '+name)
    write(out/'RESULTS.json',dict(status='PASS_SYNTHETIC_PACKAGE_LINK_POLICY',cases=results,
        actual_image_file_identity_verified=False,original_runtime_qualified=False,catalog_credit_added=0,
        cleanup_action='These are disposable software fixtures. Remove this exact owned output after validation/publication; unlink fixture links without following their targets.'))
    print('PASS 2 synthetic package-link admissions and7 explicit rejections; no original-runtime credit')
    return 0


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,required=True);args=parser.parse_args()
    try:sys.exit(check(args.out))
    except Exception as failure:print('FAIL2: '+str(failure),file=sys.stderr);sys.exit(2)
