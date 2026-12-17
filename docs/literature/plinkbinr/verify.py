#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare plinkbinr locate with a trusted isolated installation of the pinned R package."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

COMMIT = 'fd2a23a7b47fa3f01476af9515e2e49bf366ea76'
BUNDLED = {
    'plink_Windows.exe': 'a29f76abe1fc61026922116d262373b529b75b4a1333e0e4d543b031454cb647',
    'plink_Darwin': 'debaa605d05498b40d4fdbb12cde1cdacfd74775a42633bea2c44306ba175c89',
    'plink_Linux': '6e0c01bec5cb8a0d3d9d089492c545a5cbc4c8122f7b75a3f7523684855085d0',
}

def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as src:
        for chunk in iter(lambda: src.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()

def check(ok, message):
    if not ok:
        raise RuntimeError(message)

def verify(args, root):
    library = args.library.resolve(strict=True)
    pkg = library / 'plinkbinr'
    for name, expected in BUNDLED.items():
        check(sha(pkg / 'bin' / name) == expected, 'Unexpected upstream file ' + name)
    script = root / 'compare.R'
    script.write_text('''a <- commandArgs(trailingOnly = TRUE)
library(plinkbinr, lib.loc = a[1])
writeLines(c(Sys.info()[["sysname"]], as.character(packageVersion("plinkbinr", lib.loc = a[1])),
             normalizePath(get_plink_exe(), winslash="/", mustWork=TRUE)), a[2])
''', encoding='utf-8')
    upstream = root / 'lookup.txt'
    subprocess.run([args.rscript, '--vanilla', script, library, upstream], check=True, cwd=root)
    host, version, result = upstream.read_text(encoding='utf-8').splitlines()
    ref = Path(result).resolve(strict=True)
    check(version == '0.0.0.9000' and ref.name in BUNDLED, 'Unexpected R lookup result')
    check(ref == (pkg / 'bin' / ref.name).resolve(), 'R resolved another library')
    jar = args.jar.resolve(strict=True)

    def run(case, lib, expected):
        output = root / case
        p = subprocess.run([args.java, '-jar', jar, 'plinkbinr', 'locate', '--library', lib,
                            '--out', output, '--no-config', '--no-log'], cwd=root,
                           capture_output=True, timeout=90)
        check(p.returncode == expected, (case, p.returncode, p.stderr[-1000:]))
        status = json.loads((output / 'analysis-status.json').read_text(encoding='utf-8'))
        check(status['exit_code'] == expected, status)
        if expected:
            tag = 'SKIP3' if expected == 3 else 'FAIL2'
            check(tag in (output / 'WARNINGS.md').read_text(encoding='utf-8')
                  and tag.encode() in p.stderr, 'Missing ' + tag)
            check(not (output / 'plink.tsv').exists(), 'Unexpected result on failure')
        return output

    directory = run('installed', library, 0)
    with (directory / 'plink.tsv').open(encoding='utf-8', newline='') as f:
        row, = csv.DictReader(f, delimiter='\t')
    check(row['platform'] == host and row['package_version'] == version, row)
    check(Path(row['path']).resolve(strict=True) == ref, row)
    check(row['sha256'] == sha(ref) == BUNDLED[ref.name] and row['matches_reference_binary'] == 'true', row)
    run('unavailable', root / 'absent', 3)
    broken = root / 'invalid' / 'plinkbinr'
    broken.mkdir(parents=True)
    (broken / 'DESCRIPTION').write_text('Package: different\nVersion: 1\n', encoding='utf-8')
    run('wrong_package', broken.parent, 2)
    return dict(jar_sha256=sha(jar), source_commit=COMMIT, package_version=version,
                bundled_sha256=BUNDLED, host=host, binary_name=ref.name,
                matched_r_path=True, exit_checks=dict(installed=0, absent=3, wrong_package=2))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--java', default='java')
    p.add_argument('--rscript', default='Rscript')
    for name in ('jar', 'library', 'out'):
        p.add_argument('--' + name, required=True, type=Path)
    args = p.parse_args()
    with tempfile.TemporaryDirectory(prefix='plinkbinr-check-') as temp:
        report = verify(args, Path(temp))
    text = json.dumps(report, indent=2, sort_keys=True)
    with args.out.open('x', encoding='utf-8', newline='\n') as out:
        out.write(text + '\n')
    print(text)

if __name__ == '__main__':
    main()
