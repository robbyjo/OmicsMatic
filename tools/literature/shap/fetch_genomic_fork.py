"""Separate, explicit preparation of the exact licensed genomic SHAP Python source.

This downloader never runs during analysis and installs/executes no package.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import urllib.error
import urllib.request


COMMIT = '29d2ffab405619340419fc848de6b53e2ef0f00c'
NOTEBOOK = 'notebooks/deep_explainer/Tensorflow%20DeepExplainer%20Genomics%20Example%20With%20Hypothetical%20Importance%20Scores.ipynb'
NOTEBOOK_SHA = 'a6cca68b111b859f95ef33288274a51b65e09df09dcbaa473ed28dc717b0e7ac'


def fetch(url, maximum):
    request = urllib.request.Request(url, headers={'User-Agent': 'OmicsMatic-original-genomic-source-preparation'})
    with urllib.request.urlopen(request, timeout=45) as response:
        raw = response.read(maximum + 1)
    if len(raw) > maximum:
        raise ValueError('Original source download exceeded its complete declared capacity')
    return raw


def main(args):
    lock = json.loads(args.lock.read_bytes())
    assert lock['commit'] == COMMIT and lock['repository'] == 'https://github.com/AvantiShri/shap'
    output = args.out.resolve(); output.mkdir(exist_ok=False)
    captured = []
    for row in lock['files']:
        relative = row['path']; target = output / relative
        assert relative == 'LICENSE' or relative.startswith('shap/') and relative.endswith('.py')
        assert '..' not in relative.split('/') and '\\' not in relative and ':' not in relative
        target.resolve().relative_to(output)
        raw = fetch('https://raw.githubusercontent.com/AvantiShri/shap/' + COMMIT + '/' + relative, row['bytes'])
        assert len(raw) == row['bytes'] and hashlib.sha256(raw).hexdigest() == row['sha256']
        assert hashlib.sha1(b'blob ' + str(len(raw)).encode() + b'\0' + raw).hexdigest() == row['git_blob_sha1']
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open('xb') as stream: stream.write(raw)
        captured.append(relative)
    if args.notebook:
        raw = fetch('https://raw.githubusercontent.com/AvantiShri/shap/' + COMMIT + '/' + NOTEBOOK, 1000000)
        assert hashlib.sha256(raw).hexdigest() == NOTEBOOK_SHA
        with args.notebook.open('xb') as stream: stream.write(raw)
    print(json.dumps(dict(status='PREPARED_PINNED_ORIGINAL_GENOMIC_SHAP_SOURCE', commit=COMMIT,
                          source_files=len(captured), installation_performed=False, analysis_executed=False)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lock', type=Path, required=True); parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--notebook', type=Path)
    args = parser.parse_args()
    try: main(args)
    except Exception as error:
        unavailable = isinstance(error, (urllib.error.URLError, TimeoutError, PermissionError, FileNotFoundError))
        code = 3 if unavailable else 2
        print(('SKIP3 PREPARATION UNAVAILABLE: ' if unavailable else 'FAIL2 NO PREPARED SOURCE ADMITTED: ') + str(error)
            + '\nREQUIRED ACTION: Restore permitted network/download access or supply exact pinned offline files when unavailable; skip dependent analysis. For integrity, capacity or malformed inputs, diagnose the named source failure and retry NEW paths. Never substitute another fork, package edition or model.', file=sys.stderr)
        sys.exit(code)
