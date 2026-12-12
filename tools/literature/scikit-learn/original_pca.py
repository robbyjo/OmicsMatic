"""Direct release-matched reference for centered, dense, unwhitened scikit-learn PCA."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import sys
import tarfile
import warnings
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import scipy
import sklearn
from sklearn.decomposition import PCA


VERSIONS = ('1.3.2', '1.7.1')


def h(data):
    return hashlib.sha256(data).hexdigest()


def hash_file(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read_matrix(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as inp:
        rows = csv.reader(inp, delimiter='\t')
        header = next(rows)
        if header[0] != 'sample' or len(header) < 2 or len(set(header[1:])) != len(header)-1:
            raise ValueError('Expected sample then distinct named features')
        data = list(rows)
    sample_ids = [r[0] for r in data]
    if len(set(sample_ids)) != len(sample_ids):
        raise ValueError('Duplicate sample IDs')
    matrix = np.array([r[1:] for r in data], dtype=np.float64)
    if matrix.shape != (len(sample_ids), len(header)-1) or not np.isfinite(matrix).all():
        raise ValueError('Matrix must be rectangular and finite')
    return sample_ids, header[1:], matrix


def source(args):
    version = sklearn.__version__
    meta_url = 'https://pypi.org/pypi/scikit-learn/' + version + '/json'
    with urlopen(meta_url, timeout=60) as reply:
        md = json.load(reply)
    sdist = next(r for r in md['urls'] if r['packagetype'] == 'sdist')
    with urlopen(sdist['url'], timeout=120) as response:
        archive = response.read()
    if h(archive) != sdist['digests']['sha256']:
        raise ValueError('Published sdist SHA-256 differs')
    installed = Path(sklearn.__file__).parent
    payloads = {}
    with tarfile.open(fileobj=io.BytesIO(archive), mode='r:gz') as tar:
        for name in ('decomposition/_pca.py', 'decomposition/_base.py', 'utils/extmath.py'):
            member, = [item for item in tar.getmembers() if item.name.endswith('/sklearn/' + name)]
            with tar.extractfile(member) as src:
                raw = src.read()
            digest = h(raw)
            if digest != hash_file(installed / name):
                raise ValueError('Wheel implementation differs from source archive: ' + name)
            payloads['sklearn/' + name] = digest
            if name == 'decomposition/_pca.py':
                full = raw.decode().split('def _fit_full(', 1)[1].split('\n    def ', 1)[0]
                sign = 'u_based_decision=False' in full
                if 'svd_flip' not in full or sign != (version == '1.7.1'):
                    raise ValueError('Unexpected release SVD sign decision')
    report = json.loads(args.install_report.read_bytes())
    wheel_rows = []
    for item in report['install']:
        md = item['metadata']
        info = item['download_info']
        wheel_rows.append(dict(name=md['name'], version=md['version'], url=info['url'],
                               sha256=info['archive_info']['hashes']['sha256']))
    return dict(version=version, python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                source_metadata=meta_url, upstream_source=sdist['url'], source_archive_bytes=len(archive),
                source_archive_sha256=h(archive), installed_implementations_equal_sdist=payloads, wheels=wheel_rows,
                full_solver_sign_by='right singular vectors' if sign else 'left singular vectors')


def controls(args):
    args.out.mkdir(parents=True, exist_ok=False)
    # Specify the matrices analytically so the controls are reproducible even
    # when different numerical library versions are installed.
    cases = {
        'tall': [[(i*i+3*i)%17, (3*i+2)%11, 3+(i%7)**2, (5*i**2+1)%13] for i in range(1,24)],
        'wide': [[(i*i*j + 3*i*j*j +7*j)%(11+j) for j in range(1,11)] for i in range(1,7)],
        'dependent': [[i, 2*i+3, (i**2)%7, 12] for i in range(-5,7)],
        'constant': [[3,-2,5] for _ in range(6)],
        'repeated': [[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]],
        'boundary': [[1,0],[-1,0],[0,1],[0,-1]],
        'single_feature': [[i] for i in [4,9,1,7,2]],
        'invalid_nan': [[1,2],[3,float('nan')],[2,4]],
    }
    for name, mat in cases.items():
        with (args.out/(name+'.tsv')).open('w', newline='') as stream:
            writer=csv.writer(stream, delimiter='\t', lineterminator='\n')
            writer.writerow(['sample', *('x'+str(i+1) for i in range(len(mat[0])))])
            for i,row in enumerate(mat):
                writer.writerow(['s'+str(i+1),*row])
    return dict(cases={p.name:hash_file(p) for p in sorted(args.out.iterdir())})


def fit(args):
    args.out.mkdir(parents=True, exist_ok=False)
    sample_ids, feature_ids, x = read_matrix(args.matrix)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        # The direct estimator fits its authentic full singular system and
        # emits the release-specific signed scores with fit_transform.
        direct=PCA(svd_solver='full', whiten=False)
        scores=direct.fit_transform(x.copy())
        n=direct.n_components_
        selected=n
        fraction_count=None
        if args.variance is not None:
            fraction=PCA(svd_solver='full', whiten=False, n_components=args.variance)
            fraction.fit(x.copy())
            fraction_count=int(fraction.n_components_)
            selected=min(selected,fraction_count)
        if args.components is not None:
            if not 1 <= args.components <= n:
                raise ValueError('Requested component count outside full SVD bounds')
            selected=min(selected,args.components)
        if args.check_default:
            default=PCA()
            default.fit(x.copy())
            solver=default._fit_svd_solver
        else:
            solver=None
    singular=direct.singular_values_
    np.savez_compressed(args.out/'source.npz', sample=np.array(sample_ids), feature=np.array(feature_ids),
                        scores=scores, vectors=direct.components_.T, singular=singular,
                        variance=direct.explained_variance_, ratio=direct.explained_variance_ratio_, means=direct.mean_)
    return dict(version=sklearn.__version__,input_sha256=hash_file(args.matrix),rows=len(sample_ids),features=len(feature_ids),
                full_components=n,selected_components=selected,requested_components=args.components,
                requested_variance=args.variance,source_fraction_count=fraction_count,whiten=False,
                solver=direct._fit_svd_solver,default_solver_checked=solver,
                positive_rank=int(np.sum(singular > np.finfo(float).eps*max(x.shape)*singular.max())),
                warnings=[dict(type=item.category.__name__,message=str(item.message)) for item in caught],
                source_array_sha256=hash_file(args.out/'source.npz'))


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    cmd=p.add_subparsers(dest='operation', required=True)
    sources=cmd.add_parser('source');sources.add_argument('--install-report',type=Path,required=True)
    data=cmd.add_parser('controls');data.add_argument('--out',type=Path,required=True)
    run=cmd.add_parser('fit');run.add_argument('--matrix',type=Path,required=True);run.add_argument('--out',type=Path,required=True)
    run.add_argument('--components',type=int);run.add_argument('--variance',type=float);run.add_argument('--check-default',action='store_true')
    args=p.parse_args()
    if sklearn.__version__ not in VERSIONS:
        raise SystemExit('Use scikit-learn 1.3.2 or 1.7.1')
    result={'source':source,'fit':fit,'controls':controls}[args.operation](args)
    if args.operation=='fit':
        (args.out/'source.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
