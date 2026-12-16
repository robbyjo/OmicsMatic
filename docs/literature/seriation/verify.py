"""Check trajectory smoothing, gene order, native spectral orientation and exit codes."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tarfile
import urllib.request

if not __debug__:
    raise SystemExit('Run without -O to enable verification.')


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read(p):
    with p.open(encoding='utf-8', newline='') as f:
        return list(csv.reader(f, delimiter='\t'))


def write(p, rows):
    with p.open('x', encoding='utf-8', newline='') as f:
        csv.writer(f, delimiter='\t', lineterminator='\n').writerows(rows)


def call(name, mode, data, *opts, expected=0):
    dest = root / name
    p = subprocess.run([a.java, '-jar', a.jar, 'seriation', mode, '--input', data,
                        *opts, '--out', dest, '--no-config', '--no-log'],
                       capture_output=True, text=True, timeout=150, cwd=root)
    assert p.returncode == expected, (p.stdout, p.stderr)
    assert json.loads((dest/'analysis-status.json').read_text())['exit_code'] == expected
    if expected:
        assert ('FAIL2' if expected == 2 else 'SKIP3') in p.stderr
        assert not list(dest.glob('*.tsv'))
    return dest


parser = argparse.ArgumentParser(description=__doc__)
for name in ['java', 'jar', 'rscript', 'work', 'receipt', 'archive']:
    parser.add_argument('--'+name, type=lambda s: Path(s).resolve(), required=name != 'archive')
a = parser.parse_args()
root = a.work
root.mkdir(parents=True)
assert not a.receipt.exists()

url = 'https://cran.r-project.org/src/contrib/Archive/seriation/seriation_1.3.0.tar.gz'
archive = a.archive
if not archive:
    archive = root/'seriation_1.3.0.tar.gz'
    with urllib.request.urlopen(url, timeout=60) as source:
        archive.write_bytes(source.read())
assert sha(archive) == 'de02d40da85a196f399e1b932a5fc142ee98cb8372728a54db8cb5be9bfb80ee'
with tarfile.open(archive) as ar:
    for name in ['parameters.R', 'seriate_spectral.R']:
        (root/name).write_bytes(ar.extractfile('seriation/R/'+name).read())

# Deterministic numerical profiles, including tied times, permuted cells and noisy peaks.
times = [(k * 17 % 41) / 40 for k in range(42)]
cells = ['00'+str(i) for i in range(len(times))]
genes = ['feature_'+str(i) for i in range(16)]
raw, meta = root/'raw.tsv', root/'times.tsv'
write(meta, [['cell', 'pseudotime'], *zip(cells[::-1], times[::-1])])
write(raw, [['gene', *cells]] + [
    [gene, *[math.exp(-20*(t-(i*7 % 16)/15)**2) + math.sin(k*(i+3)+1)/7
             for k, t in enumerate(times)]] for i, gene in enumerate(genes)])

reference = Path(__file__).with_name('reference.R')
subprocess.run([a.rscript, '--vanilla', reference], check=True, timeout=90, cwd=root)
ref = read(root/'reference.tsv')
assert ref[0][1:] == [cells[i] for i in sorted(range(len(times)), key=times.__getitem__)]
assert [row[0] for row in ref[1:]] == genes
expected = {row[0]: list(map(float, row[1:])) for row in ref[1:]}
errors = []
for method in ('Spectral', 'OLO'):
    ids = (root/(method.lower()+'.txt')).read_text().splitlines()
    args = [] if method == 'Spectral' else ['--method', method]
    out = call(method, 'trajectory', raw, '--time', meta, '--rscript', a.rscript, *args)
    assert read(out/'order.tsv')[1:] == [[str(i+1), gene, str(genes.index(gene)+1)] for i, gene in enumerate(ids)]
    assert [r[0] for r in read(out/'cells.tsv')[1:]] == ref[0][1:]
    for filename, names in [('ordered.tsv', ids), ('smoothed.tsv', genes)]:
        header, *rows = read(out/filename)
        assert header == ['gene', *ref[0][1:]]
        assert [row[0] for row in rows] == names
        for row in rows:
            errors.extend(abs(float(x)-y) for x, y in zip(row[1:], expected[row[0]], strict=True))
    if method == 'Spectral':
        native = call('native', 'order', out/'smoothed.tsv')
        actual = [row[1] for row in read(native/'order.tsv')[1:]]
        assert actual == ids or actual == ids[::-1], (actual, ids)
        reversed_axis = actual != ids
        by_name = {row[0]: row for row in read(out/'smoothed.tsv')[1:]}
        assert read(native/'ordered.tsv')[1:] == [by_name[name] for name in actual]
assert max(errors) < 1e-12

call('missing', 'trajectory', raw, '--time', meta, '--rscript', root/'absent', expected=3)
write(root/'bad.tsv', [['cell', 'pseudotime'], *zip(cells[1:], times[1:])])
call('mismatch', 'trajectory', raw, '--time', root/'bad.tsv', '--rscript', a.rscript, expected=2)
receipt = dict(jar_sha256=sha(a.jar), verifier_sha256=sha(Path(__file__)), reference_sha256=sha(reference),
               upstream_archive_sha256=sha(archive), versions=(root/'versions.txt').read_text().splitlines(),
               exits=[0, 2, 3], methods=['Spectral', 'OLO'], genes=len(genes), cells=len(times),
               synthetic=True, fit_max_abs_error=max(errors), native_axis_reversed=reversed_axis)
with a.receipt.open('x', encoding='utf-8') as f:
    print(json.dumps(receipt, indent=2), file=f)
print(receipt)
