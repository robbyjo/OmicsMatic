"""Independently check the bounded public-mouse study matrix against the six original COO inputs."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.io import mmread
from scipy.io import _fast_matrix_market


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def read_gz(path):
    with gzip.open(path, 'rt') as stream:
        return [line.rstrip('\n').split('\t') for line in stream]


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def run(args):
    _fast_matrix_market.PARALLELISM = 2
    root = args.bounded
    selection = json.loads((root / 'selection.json').read_bytes())
    if selection['filter'] != 'marker' or selection['max_nuclei_per_mouse'] < 1 or selection['selected_features'] < 1:
        raise ValueError('This audit verifies the bounded donor-balanced marker selection')
    for name, item in selection['files'].items():
        assert sha(root / name) == item['sha256']
    chosen = read_table(root / 'nuclei.tsv')
    actual_features = read_table(root / 'features.tsv')
    with (root / 'expression.tsv').open() as stream:
        reader = csv.reader(stream, delimiter='\t')
        header = next(reader)
        observed = {row[0]: np.array(row[1:], dtype=float) for row in reader}
    assert len(observed) == len(chosen)
    assert header[1:] == [r['gene_id'] for r in actual_features]
    by_lib = []
    variances, means, counts = [], [], []
    all_ids = None
    maximum_error = 0.0
    populations = {r['accession']:r for r in selection['donors']}
    for accession in selection['accessions']:
        available = {name: next(args.assets.glob(accession + '*_' + name)) for name in ('matrix.mtx.gz', 'barcodes.tsv.gz', 'features.tsv.gz')}
        barcodes = [r[0] for r in read_gz(available['barcodes.tsv.gz'])]
        features = read_gz(available['features.tsv.gz'])
        ids = [r[0] for r in features]
        symbols = [r[1] for r in features]
        if all_ids is not None:
            assert all_ids == ids
        all_ids = ids
        with gzip.open(available['matrix.mtx.gz'], 'rb') as stream:
            coo = mmread(stream).tocoo()
        n = len(barcodes)
        total = np.bincount(coo.col, weights=coo.data, minlength=n)
        detected = np.bincount(coo.col, minlength=n)
        is_mito = np.array([symbol.lower().startswith('mt-') for symbol in symbols])
        mtpos = is_mito[coo.row]
        mt = np.bincount(coo.col[mtpos], weights=coo.data[mtpos], minlength=n)
        markers = []
        for symbol in ('Slc17a7', 'Gad1', 'Gad2'):
            match = coo.row == symbols.index(symbol)
            markers.append(np.bincount(coo.col[match], weights=coo.data[match], minlength=n))
        qc = (detected >= 200) & (detected <= 8000) & (mt * 20 <= total)
        eligible = np.flatnonzero(qc & (markers[0] >= 2) & (markers[1] == 0) & (markers[2] == 0))
        rank = lambda i: (hashlib.sha256(f"{selection['hash_seed']}\t{accession}\t{barcodes[i]}".encode()).digest(), barcodes[i])
        wanted = sorted(eligible, key=rank)[:selection['max_nuclei_per_mouse']]
        roster = [row for row in chosen if row['mouse'] == accession]
        assert [barcodes[i] for i in wanted] == [row['barcode'] for row in roster]
        assert populations[accession]['eligible'] == len(eligible) and populations[accession]['passed_qc'] == int(qc.sum())
        for i, row in zip(wanted, roster):
            assert [int(row[field]) for field in ('total_umi', 'detected_genes', 'mitochondrial_umi', 'Slc17a7', 'Gad1', 'Gad2')] == [int(x[i]) for x in [total, detected, mt, *markers]]
        raw = coo.tocsc()[:, wanted].T.toarray()
        expression = np.log1p(raw.astype(float) / total[wanted, None] * 10000)
        cols = {v: i for i, v in enumerate(ids)}
        numeric = expression[:, [cols[x] for x in header[1:]]]
        supplied = np.stack([observed[r['sample']] for r in roster])
        err = float(np.max(np.abs(numeric - supplied)))
        if err > 6e-11:
            raise ValueError('Source count value mismatch')
        maximum_error = max(maximum_error, err)
        by_lib.append(dict(accession=accession, nuclei=n, eligible=len(eligible), selected=len(wanted),
                           numeric_values=int(numeric.size), max_abs_error=err))
        means.append(expression.mean(axis=0))
        variances.append(expression.var(axis=0, ddof=1))
        counts.append(np.count_nonzero(raw, axis=0))
    candidates = [j for j, symbol in enumerate(symbols) if not symbol.lower().startswith('mt-') and symbol not in ('Slc17a7','Gad1','Gad2')
                  and all(c[j] >= max(3, np.ceil(0.05 * selection['max_nuclei_per_mouse'])) for c in counts)]
    score = np.zeros(len(ids))
    for mean, variance in zip(means, variances):
        ordered = sorted(candidates, key=lambda i: (mean[i], ids[i]))
        for group in np.array_split(ordered, min(20, len(ordered))):
            disp = variance[group] / mean[group]
            sd = disp.std()
            if sd > 0:
                score[group] += (disp - disp.mean()) / sd
    score /= len(by_lib)
    top = sorted(candidates, key=lambda j: (-score[j], ids[j]))[:len(actual_features)]
    assert [ids[i] for i in top] == header[1:]
    score_error = float(max(abs(score[i] - float(row['mean_standardized_dispersion'])) for i, row in zip(top, actual_features)))
    assert score_error < 1e-9
    return dict(study='P062', status='passed', rows=len(chosen), columns=len(top), values=sum(r['numeric_values'] for r in by_lib),
                ordered_features_exact=True, candidate_features=len(candidates), all_nucleus_selection_ranks_exact=True,
                max_abs_expression_difference=maximum_error, max_abs_gene_dispersion_difference=score_error,
                independently_computed='Raw COO counts, integer mitochondrial criterion, barcode hash order, direct dense log1p normalization, within-mouse dense variance and mean-abundance bins.',
                cohort=by_lib, expression_sha256=sha(root/'expression.tsv'), verifier_sha256=sha(Path(__file__)))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--assets', type=Path, required=True)
    cli.add_argument('--bounded', type=Path, required=True)
    print(json.dumps(run(cli.parse_args()), indent=2))
