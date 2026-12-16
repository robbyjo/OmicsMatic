"""Check boostrfe against pinned P023 source blocks on public and synthetic data."""
import argparse
from contextlib import redirect_stdout
from hashlib import file_digest, sha256
import io
import json
import os
from pathlib import Path
import subprocess
import sys

for key in ['MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS']:
    os.environ[key] = '1'

import numpy as np
import pandas as pd
import scipy.stats
import xgboost as xgb
from hyperopt import Trials
from shaphypetune import BoostRFE

BACKMAN = 'Backman_2021_86_M1_001.summary_statistics.csv'
PINS = {
    BACKMAN: 'e0e5d171491952bb36f6a47f2f6abaadcb00f16e6a8ff70c572a0476c1f503e3',
    's_het.tsv': 'eff4c16f1fa7ae47efc27d838b1a400039b188219c4d29b13f404811088e2f0c',
    'celltype_nTPM.tsv': 'eb7d2e3938bbb8376bb9a50a866b47bf757c46c3872f28a052eaf781947ff4fa',
    'prepare_features.py': '2babf07c8c97e76811e17209702266d972c5107d7815fb9abcb739f5316fc10d',
    'prepare_features_signed.py': '9969fdbcea48efe61c3f8286f8cd4cf3db992d2eea5cd42549e8e7e49048a3fd',
}


def digest(file):
    with file.open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def panel(files):
    trait = pd.read_csv(io.BytesIO(files[BACKMAN]))
    s = pd.read_csv(io.BytesIO(files['s_het.tsv']), sep='\t')
    g = pd.read_csv(io.BytesIO(files['celltype_nTPM.tsv']), sep='\t')
    a = s[['ensg','chrom','post_mean']].merge(g.iloc[:,:3], on='ensg', how='outer')
    a = a.merge(trait, on='ensg').drop_duplicates('ensg')
    a = a[a.chrom.isin(['chr'+str(i) for i in range(1,23)]+['chrX']) & (a.standard_error > 0)]
    a = a.dropna(subset=['beta','standard_error'])
    if len(a) != 17794:
        raise ValueError('Unexpected public panel size')
    return a


def synthetic():
    rng = np.random.default_rng(23)
    n = 512
    z = rng.normal(size=n)
    return pd.DataFrame(dict(ensg=['G'+str(i) for i in range(n)],
                             chrom=np.repeat(['chr1','chrX'],n//2),
                             beta=z+rng.normal(size=n)*.12, standard_error=rng.uniform(.1,.3,n),
                             post_mean=z, a=rng.normal(size=n), b=rng.normal(size=n), c=rng.normal(size=n)))


def reference(source, data, recursive):
    """Pin and run only the numerical block from each study script."""
    source = source.decode()
    body = source[source.index('X = data.drop'):source.index('truth_all = y')]
    body = body.replace('gpu_id=0,', 'n_jobs=1,').replace('"gpu_hist"', '"hist"').replace('n_jobs=-1', 'n_jobs=1')
    body = body.replace('    clf = model.estimator_',
                        '    audit.append((chrom, model.ranking_.copy(), list(model.score_history_), '
                        'model.estimator_.best_iteration, model.predict(X_test1)))\n    clf = model.estimator_')
    if recursive:
        body = body.replace('min_features_to_select=X.shape[1]', 'min_features_to_select=2')
        body = body.replace('for chrom in chroms:', "for chrom in ['chr1', 'chrX']:")
        body = body.replace('    clf = model.estimator_', '    clf = model')
    ctx = dict(data=data, pd=pd, np=np, scipy=scipy, xgb=xgb, Trials=Trials, BoostRFE=BoostRFE, audit=[])
    with redirect_stdout(io.StringIO()):
        exec(body, ctx)
    return ctx


def run(args, name, mode, extra=(), code=0):
    dest = args.work / name
    cmd = [args.java,'-jar',args.jar,'boostrfe',mode,'--input',args.work/'input.tsv',
           '--out',dest,*extra,'--no-log','--no-config']
    result = subprocess.run(cmd, cwd=args.work, capture_output=True, encoding='utf8', errors='replace', timeout=900)
    if result.returncode != code or not (dest/'analysis-status.json').is_file():
        raise RuntimeError(f'{name} exit {result.returncode} {result.stdout} {result.stderr}')
    return dest


def verify(args, files, frame, recursive):
    tag = 'recursive' if recursive else 'public'
    path = args.work/'input.tsv'
    frame.to_csv(path, index=False, sep='\t', na_rep='NA')
    df = pd.read_csv(path, sep='\t', float_precision='round_trip')
    opts = ['--minimum','2','--chromosomes','present'] if recursive else []
    fit = run(args, tag, 'fit', ['--python',sys.executable,*opts])
    def read(name):
        return pd.read_csv(fit/(name+'.tsv'), sep='\t', float_precision='round_trip')
    targets, features, held, masks, scores, folds = map(read, [
        'targets','features','heldout','selection','history','folds'])
    for table in [targets,features,held]:
        np.testing.assert_array_equal(table.ensg, df.ensg)
    for table in [targets,held]:
        np.testing.assert_array_equal(table.chrom, df.chrom)

    for target, filename, column in [('signed','prepare_features_signed.py','pred_beta'),
                                     ('magnitude','prepare_features.py','pred_magnitude')]:
        ctx = reference(files[filename], df, recursive)
        np.testing.assert_array_equal(targets[target], ctx['y'])
        np.testing.assert_allclose(targets[target+'_weight'], ctx['weights'], rtol=1e-14, atol=0)
        np.testing.assert_array_equal(features[column], ctx['preds_all'])
        for chrom, ranking, history, best, pred in ctx['audit']:
            np.testing.assert_array_equal(held.loc[df.chrom == chrom,column], pred)
            mask = masks[(masks.target==target) & (masks.chrom==chrom)]
            score = scores[(scores.target==target) & (scores.chrom==chrom)]
            fold = folds[(folds.target==target) & (folds.chrom==chrom)]
            np.testing.assert_array_equal(mask.feature, ctx['X'].columns)
            np.testing.assert_array_equal(mask['rank'], ranking)
            np.testing.assert_array_equal(mask.selected, ranking==1)
            np.testing.assert_array_equal(score.negative_spearman, history)
            np.testing.assert_array_equal(fold.best_iteration, [best])
        for key in ['s_het_corr','train_corr','val_corr']:
            np.testing.assert_allclose(folds.loc[folds.target==target,key],ctx[key],rtol=1e-14,atol=1e-15,equal_nan=True)

    if recursive:
        if len(folds)!=4 or len(scores)!=12 or not (masks['rank']>1).any():
            raise ValueError('Synthetic case did not exercise elimination')
        run(args, 'missing', 'fit', ['--python',args.work/'absent.exe',*opts], 3)
        run(args, 'invalid', 'fit', ['--python',sys.executable,'--minimum','5','--chromosomes','present'], 2)
    elif len(folds)!=46 or len(scores)!=46 or len(masks)!=184 or not masks.selected.all():
        raise ValueError('Unexpected public fold or mask counts')
    return dict(genes=len(frame), models=len(folds), scores=len(scores), ranks=len(masks),
                eliminated=int((~masks.selected).sum()), input_sha256=digest(path),
                outputs={p.name:digest(p) for p in sorted(fit.glob('*.tsv'))})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ['java','jar','source','work','receipt']:
        parser.add_argument('--'+key, required=True, type=lambda x: Path(x).resolve())
    args = parser.parse_args()
    files = {name:(args.source/name).read_bytes() for name in PINS}
    if {key:sha256(content).hexdigest() for key,content in files.items()} != PINS:
        raise ValueError('Restore unmodified P023 v3 files. See docs/literature/boostrfe.md')
    args.work.mkdir(parents=True,exist_ok=False)
    report = dict(jar_sha256=digest(args.jar), verifier_sha256=digest(Path(__file__)), source_sha256=PINS,
                  recursive=verify(args, files, synthetic(), True),
                  public=verify(args, files, panel(files), False),
                  checks=['predictions_exact','ranks_exact','scores_exact','missing_exit3','invalid_exit2'],
                  scope='P023 v3, CPU hist, reduced public predictor panel and synthetic recursive selection')
    with args.receipt.open('x',encoding='utf-8') as stream:
        json.dump(report,stream,indent=2,sort_keys=True)
        stream.write('\n')
    print('PASS. Matched P023 CPU reference on public and synthetic tables.')


if __name__ == '__main__':
    main()
