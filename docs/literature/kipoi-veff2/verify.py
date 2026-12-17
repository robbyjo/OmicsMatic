"""Verify P154 scalar arithmetic on anonymous controls and public annotation counts."""
import argparse
from contextlib import closing
import csv
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
import tempfile
import urllib.request
import warnings
import xml.etree.ElementTree as ET

import numpy as np
import openpyxl


KP = 'https://raw.githubusercontent.com/kipoi/kipoi-veff2/63e42a48b6fd9d8243b9a32aaf187f920cba0c02/'
DR = 'https://raw.githubusercontent.com/PMBio/deeprvat/c60c2c74c8ba0370de96c98dfa85f43fc04f5521/'
PMC = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/'
TABLE = '41588_2024_1919_MOESM4_ESM.xlsx'
URLS = {
    'scores.py': KP + 'kipoi_veff2/scores.py',
    'annotations.py': DR + 'deeprvat/annotations/annotations.py',
    'deepSEA.snakefile': DR + 'pipelines/annotations/deepSEA.snakefile',
    TABLE: PMC + TABLE,
    'article.xml': PMC + 'PMC11525182.1.xml',
}
DIGESTS = {
    'scores.py': '11bb450760b39f10f20ce1f02cafe750d16867d3f4596d3211d151f8ca6e64a6',
    'annotations.py': 'b24a8930ddbacb6effdbbb73ba71754841a52dac9e03c95abf5b21e4abb8f922',
    'deepSEA.snakefile': '1806c95924b8403c84cc62fdc2d7f92ef1009dd6db42204712eb5a59c411f812',
    TABLE: '9d788fe7a1b88001d3acd6db689bff876d8c94bb09124f81855e2bd36818b0c1',
    'article.xml': 'db2dca5dafe1882d8e1412a2059f43656fed1a408ad1585366c59e64bd724aad',
}


def sources(folder):
    result = {}
    for name, url in URLS.items():
        path = folder / name
        if path.exists():
            raw = path.read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=45) as handle:
                raw = handle.read(2_000_000)
        if sha256(raw).hexdigest() != DIGESTS[name]:
            raise ValueError('Check the pinned source for ' + name)
        result[name] = raw
    return result


def public(pins):
    article = ' '.join(''.join(ET.fromstring(pins['article.xml']).itertext()).split())
    assert 'first six PCs' in article and '919 predicted variant effects' in article
    with closing(openpyxl.load_workbook(BytesIO(pins[TABLE]), read_only=True, data_only=True)) as wb:
        sheet = wb['Table S3 | Annotations']
        labels = [(i, row[0]) for i, row in enumerate(sheet.iter_rows(values_only=True), 1)
                  if len(row) >= 3 and row[2] == 'kipoi-veff2']
    assert labels == [(3 + k, f'DeepSEA PC{k}') for k in range(1, 7)]
    assert "-s 'diff'" in pins['deepSEA.snakefile'].decode().splitlines()[13]
    return dict(channels=919, components=len(labels), table_rows=[i for i, _ in labels],
                score='diff')


def write(path, labels, records):
    with path.open('x', encoding='utf8', newline='') as handle:
        out = csv.writer(handle, delimiter='\t', lineterminator='\n')
        out.writerow(labels.split())
        out.writerows(records)
    return path


def read(path):
    with path.open(encoding='utf8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def check(args, root, pins):
    def run(op, source, name, *options, code=0):
        dest = root / name
        cmd = [args.java, '-jar', args.jar.resolve(), 'kipoi-veff2', op, '--input', source,
               '--out', dest, *options, '--no-config', '--no-log']
        result = subprocess.run(cmd, cwd=root, timeout=90, capture_output=True)
        assert result.returncode == code, (name, result.returncode, result.stderr[:360])
        assert json.loads((dest / 'analysis-status.json').read_text())['exit_code'] == code
        if code:
            assert ('SKIP3' if code == 3 else 'FAIL2') in (dest / 'WARNINGS.md').read_text()
            assert not any((dest / f).exists() for f in ('scores.tsv', 'components.tsv', 'summary.tsv'))
        return dest

    # The pinned module contains only numerical transforms, NumPy and standard imports.
    reference = {}
    exec(compile(pins['scores.py'], 'scores.py', 'exec'), reference)
    rng = np.random.default_rng(154)
    n = 12
    ref, alt = rng.random((2, n, 919))
    grid = np.array([-0.1, 0, 1e-300, 0.25, 0.5, 0.75, np.nextafter(1., 0.), 1, 1.2])
    ref[0, :81] = np.repeat(grid, 9)
    alt[0, :81] = np.tile(grid, 9)
    header = 'id channel ref alt'
    pairs = write(root / 'pairs.tsv', header,
                  ((f'b{i}', j+1, ref[i,j], alt[i,j]) for i in range(n) for j in range(919)))
    scores = run('score', pairs, 'scores')
    observed = read(scores / 'scores.tsv')
    assert len(observed) == n*919
    assert all(r['id'] == f'b{i//919}' and int(r['channel']) == i%919+1 for i, r in enumerate(observed))
    warnings_text = (scores / 'WARNINGS.md').read_text()
    assert all(s in warnings_text for s in ('outside', 'endpoints', 'NaN'))
    checked = {}
    with warnings.catch_warnings(), np.errstate(all='ignore'):
        warnings.simplefilter('ignore', RuntimeWarning)
        warnings.simplefilter('ignore', UserWarning)
        for key in reference['AVAILABLE_SCORING_FUNCTIONS']:
            expected = reference[key](ref, alt).ravel()
            actual = np.array([float(r[key]) for r in observed])
            np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=1e-13, equal_nan=True)
            mask = np.isfinite(expected)
            checked[key] = dict(finite=int(mask.sum()), nan=int(np.isnan(expected).sum()),
                                infinite=int(np.isinf(expected).sum()),
                                max_abs_error=float(np.max(np.abs(expected[mask]-actual[mask]))))
    assert len(checked) == 7

    # Apply the authors' supplied-center and array projection equations to
    # synthetic axes only. Evaluate directly on the Java diff column.
    means, sds = rng.random(919), rng.random(919)+0.2
    components = np.linalg.qr(rng.standard_normal((919, 6)))[0].T
    basis = write(root / 'axes.tsv', 'channel mean sd pc1 pc2 pc3 pc4 pc5 pc6',
                  ((j+1, means[j], sds[j], *components[:,j]) for j in range(919)))
    formulas = pins['annotations.py'].decode().splitlines()
    assert 'fillna(0)' in formulas[743]
    code = '\n'.join(formulas[j-1].strip() for j in (761, 792))
    x = reference['diff'](ref, alt)
    errors = []
    for fill in (False, True):
        source = scores / 'scores.tsv'
        if fill:
            x[:, ::101] = np.nan
            source = write(root / 'missing_scores.tsv', 'id channel diff',
                           ((f'b{i}', j+1, 'NA' if np.isnan(x[i,j]) else x[i,j])
                            for i in range(n) for j in range(919)))
        projected = run('project', source, f'projection_{fill}', '--basis', basis)
        namespace = dict(np=np, X=np.nan_to_num(x), means=means, sds=sds, components=components)
        exec(code, namespace)
        results = read(projected / 'components.tsv')
        assert [r['id'] for r in results] == [f'b{i}' for i in range(n)]
        matrix = np.array([[float(r[f'DeepSEA_PC_{j}']) for j in range(1, 7)] for r in results])
        np.testing.assert_allclose(matrix, namespace['X_pca'], atol=1e-12, rtol=1e-12)
        errors.append(float(np.max(np.abs(matrix-namespace['X_pca']))))
        assert int(read(projected / 'summary.tsv')[0]['filled']) == int(np.isnan(x).sum())
    run('score', root / 'absent.tsv', 'missing', code=3)
    duplicate = write(root / 'duplicate.tsv', header, [['b', 1, 0.1, 0.2]]*2)
    run('score', duplicate, 'duplicate', code=2)
    run('project', scores / 'scores.tsv', 'absent_basis', '--basis', root / 'absent.tsv', code=3)
    partial = write(root / 'short.tsv', 'id channel diff', [['a', 1, 0.1]])
    run('project', partial, 'partial', '--basis', basis, code=2)
    return dict(pairs=len(observed), scalar_checks=len(observed)*len(checked), transforms=checked,
                projection_checks=n*6*2, filled=int(np.isnan(x).sum()), max_projection_error=max(errors),
                skip3=2, fail2=2)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('source','java','jar','out'):
        parser.add_argument('--'+arg, type=Path, required=True)
    args = parser.parse_args()
    pins = sources(args.source)
    report = dict(jar_sha256=sha256(args.jar.read_bytes()).hexdigest(),
                  upstream_sha256=DIGESTS, source_urls=URLS, study=public(pins))
    with tempfile.TemporaryDirectory() as tmp:
        report['synthetic'] = check(args, Path(tmp), pins)
    with args.out.open('x', encoding='utf8') as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write('\n')
