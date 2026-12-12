"""Prepare source-backed sample-by-gene data from the six mouse discovery libraries.

Requires NumPy and SciPy. The bounded defaults select a marker-defined group and
equal numbers per mouse. Use --cell-filter none --nuclei-per-mouse 0 --genes 0
to retain every deposited barcode and feature. This can produce a large TSV.
"""
import argparse
import csv
import gzip
import hashlib
import json
import shutil
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.io import mmread
from scipy.io import _fast_matrix_market


ACCESSIONS = ['GSM' + str(i) for i in range(8850983, 8850989)]
MARKERS = ('Slc17a7', 'Gad1', 'Gad2')


def hash_file(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read_tsv(path):
    with gzip.open(path, 'rt') as f:
        return list(csv.reader(f, delimiter='\t'))


def rank_key(barcode, accession, seed):
    return hashlib.sha256(f'{seed}\t{accession}\t{barcode}'.encode()).digest()


def prepare_sample(assets, source, features, args):
    paths = {}
    for row in source:
        name = row['filename']
        path = assets / name
        if path.stat().st_size != row['bytes'] or hash_file(path) != row['sha256']:
            raise ValueError('Reference file length or SHA-256 differs: ' + name)
        for key in ('features.tsv.gz', 'barcodes.tsv.gz', 'matrix.mtx.gz'):
            if name.endswith(key):
                paths[key] = path
    genes = read_tsv(paths['features.tsv.gz'])
    if features is not None and genes != features:
        raise ValueError('Feature identities or order differ across libraries')
    ids = [r[0] for r in genes]
    symbols = np.array([r[1] for r in genes])
    if len(set(ids)) != len(ids) or {r[2] for r in genes} != {'Gene Expression'}:
        raise ValueError('Expected unique gene IDs in a single expression assay')
    accession = source[0]['accession']
    labels = [r[0] for r in read_tsv(paths['barcodes.tsv.gz'])]
    if len(set(labels)) != len(labels):
        raise ValueError('Duplicate cell barcode within ' + accession)
    with gzip.open(paths['matrix.mtx.gz'], 'rb') as stream:
        matrix = mmread(stream).T.tocsr()
    if matrix.shape != (len(labels), len(genes)) or matrix.data.min() < 1:
        raise ValueError('Count matrix and metadata disagree')
    matrix.sum_duplicates()
    total = matrix.sum(axis=1).A1
    detected = np.diff(matrix.indptr)
    mito = np.array([s.lower().startswith('mt-') for s in symbols])
    if not mito.any():
        raise ValueError('Mitochondrial gene symbols unavailable')
    mito_count = matrix[:, mito].sum(axis=1).A1
    qc = (detected >= 200) & (detected <= 8000) & (mito_count <= 0.05 * total)
    marker_index = []
    for marker in MARKERS:
        ix = np.flatnonzero(symbols == marker)
        if ix.size != 1:
            raise ValueError('Expected one feature for ' + marker)
        marker_index.append(int(ix[0]))
    mark = matrix[:, marker_index].toarray()
    marker = (mark[:, 0] >= 2) & (mark[:, 1] == 0) & (mark[:, 2] == 0)
    keep = {'none': np.ones_like(qc), 'qc': qc, 'marker': qc & marker}[args.cell_filter]
    eligible = np.flatnonzero(keep)
    if args.nuclei_per_mouse and len(eligible) < args.nuclei_per_mouse:
        raise ValueError('Insufficient eligible nuclei in ' + accession)
    if args.nuclei_per_mouse:
        order = sorted(eligible, key=lambda i: (rank_key(labels[i], accession, args.seed), labels[i]))
        selected = np.array(order[:args.nuclei_per_mouse], dtype=int)
    else:
        selected = eligible
    if selected.size < 2:
        raise ValueError('At least two eligible observations needed in ' + accession)
    chosen = matrix[selected].astype(np.float64)
    divisor = total[selected].astype(float)
    if np.any(divisor == 0):
        raise ValueError('A retained barcode has zero total UMI')
    chosen.data *= np.repeat(10000.0 / divisor, np.diff(chosen.indptr))
    np.log1p(chosen.data, out=chosen.data)
    group = source[0]['group']
    obs = [(accession + ':' + labels[i], accession, group, labels[i], int(total[i]), int(detected[i]),
            int(mito_count[i]), *(int(v) for v in mark[i])) for i in selected]
    metrics = dict(accession=accession, group=group, deposited_barcodes=len(labels), features=len(ids),
                   input_nonzero=matrix.nnz, passed_qc=int(qc.sum()), passed_qc_and_markers=int((qc & marker).sum()),
                   eligible=len(eligible), retained=len(selected))
    return genes, chosen, obs, metrics


def select_features(features, matrices, num):
    q = len(features)
    if num == 0:
        return np.arange(q), np.full(q, np.nan), q
    ids = np.array([r[0] for r in features])
    candidate = np.array([r[1] not in MARKERS and not r[1].lower().startswith('mt-') for r in features])
    for mat in matrices:
        candidate &= mat.getnnz(axis=0) >= max(3, int(np.ceil(0.05 * mat.shape[0])))
    cand = np.flatnonzero(candidate)
    if cand.size < num:
        raise ValueError(f'Only {cand.size} common detected eligible genes for {num} requested')
    ranks = np.zeros(q)
    for mat in matrices:
        mean = np.asarray(mat.mean(axis=0)).ravel()
        sq = np.asarray(mat.power(2).mean(axis=0)).ravel()
        variance = np.maximum(sq - mean**2, 0) * mat.shape[0] / (mat.shape[0] - 1)
        ordered = cand[np.lexsort((ids[cand], mean[cand]))]
        for indices in np.array_split(ordered, min(20, len(ordered))):
            dispersion = variance[indices] / mean[indices]
            sd = np.std(dispersion, ddof=0)
            if sd > 0:
                ranks[indices] += (dispersion - np.mean(dispersion)) / sd
    ranks /= len(matrices)
    chosen = cand[np.lexsort((ids[cand], -ranks[cand]))[:num]]
    return chosen, ranks, len(cand)


def write_table(path, header, rows):
    with path.open('w', newline='', encoding='utf-8') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def run(args):
    if args.out.exists() or args.genes < 0 or args.nuclei_per_mouse < 0:
        raise ValueError('Use a new destination and nonnegative sizes')
    _fast_matrix_market.PARALLELISM = 2
    refs = json.loads(args.reference_files.read_bytes())
    if isinstance(refs, dict):
        refs = refs['files']
    if len(refs) != 18 or Counter(r['accession'] for r in refs) != {a: 3 for a in ACCESSIONS}:
        raise ValueError('Expected the six verified discovery library triplets')
    matrices, rosters, recipients = [], [], []
    genes = None
    for accession in ACCESSIONS:
        part = [r for r in refs if r['accession'] == accession]
        genes, mat, obs, summary = prepare_sample(args.assets, part, genes, args)
        matrices.append(mat)
        rosters.append(obs)
        recipients.append(summary)
        print(accession, 'eligible', summary['eligible'], 'selected', summary['retained'], flush=True)
    indices, scores, candidates = select_features(genes, matrices, args.genes)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=args.out.name + '.partial-', dir=args.out.parent))
    try:
        with (staging / 'expression.tsv').open('w', encoding='utf-8', newline='') as stream:
            writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
            writer.writerow(['sample', *(genes[i][0] for i in indices)])
            for mat, obs in zip(matrices, rosters):
                subset = mat[:, indices].tocsr()
                for start in range(0, mat.shape[0], 16):
                    for record, row in zip(obs[start:start+16], subset[start:start+16].toarray()):
                        writer.writerow([record[0], *(format(x, '.12g') for x in row)])
        write_table(staging / 'nuclei.tsv',
                    ['sample', 'mouse', 'cohort', 'barcode', 'total_umi', 'detected_genes', 'mitochondrial_umi', *MARKERS],
                    (row for obs in rosters for row in obs))
        write_table(staging / 'features.tsv', ['gene_id', 'gene_symbol', 'mean_standardized_dispersion'],
                    ((genes[i][0], genes[i][1], format(scores[i], '.12g') if args.genes else '') for i in indices))
        names = ['expression.tsv', 'nuclei.tsv', 'features.tsv']
        doc = dict(study='P062', accessions=ACCESSIONS, scope='Independent reconstruction from six discovery libraries',
                   filter=args.cell_filter, max_nuclei_per_mouse=args.nuclei_per_mouse, selected_features=len(indices),
                   candidate_features=candidates, retained_nuclei=sum(x['retained'] for x in recipients), hash_seed=args.seed,
                   normalized='Natural log1p of whole-library counts per ten thousand', donors=recipients,
                   eligible_definition='200 to 8000 detected genes inclusive, at most five percent mitochondrial UMIs; marker filter also requires Slc17a7 >= 2, Gad1 = 0, Gad2 = 0.',
                   rank='Per mouse, restrict to genes detected in at least max(3, ceil(0.05*n)) selected nuclei of every mouse; remove mitochondrial and gate genes. Standardize sample variance/mean of log-normalized expression in 20 equal-count abundance bins. Rank the mean of six standardized values, breaking ties by Ensembl ID. With --genes 0 keep input gene order and omit variable-gene filtering.',
                   input_rows='One row per nucleus; mouse is the biological replicate.',
                   source_sha256=hash_file(Path(__file__)),
                   files={name: dict(bytes=(staging/name).stat().st_size, sha256=hash_file(staging/name)) for name in names})
        (staging / 'selection.json').write_text(json.dumps(doc, indent=2) + '\n')
        staging.rename(args.out)
    finally:
        if staging.exists():
            shutil.rmtree(staging)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--assets', type=Path, required=True)
    cli.add_argument('--reference-files', type=Path, required=True)
    cli.add_argument('--out', type=Path, required=True)
    cli.add_argument('--cell-filter', choices=('none', 'qc', 'marker'), default='marker')
    cli.add_argument('--nuclei-per-mouse', type=int, default=128)
    cli.add_argument('--genes', type=int, default=512)
    cli.add_argument('--seed', type=int, default=20261212)
    run(cli.parse_args())
