"""Independent P244 aggregate arithmetic check using released numeric factor tables.

Reconstruct the two comparisons in the released figure script. No individual data are read.
The released R scripts describe how to align the published matrices. They are
checksum-checked as documentation and are never executed. The article gives
rounded Pearson estimates and a rounded P value for U only.

Reference locations at COMMIT:
    fig_3_overlap_and_bar.R lines 135-221 (comparison and test)
    matrix_comparison_utils.R lines 275-298 (zero padding)
    paired_matrix_comparison_utils.R lines 62-147, 170-245, 271-296,
    317-399 (joint alignment of columns of U and V)
Use Python 3.14 with NumPy and SciPy. An optional command line argument
points to an offline mirror containing the files returned by sources().
"""

import hashlib
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations, product
from pathlib import Path
import urllib.request

import numpy as np
from scipy.stats import norm


COMMIT = 'bbda8297ed2e26d11cbdb71ade1641f3989cbf31'
ROOT = 'https://raw.githubusercontent.com/aomdahl/gleanr_workflow/' + COMMIT + '/'
HELPERS = 'src/matrix_similarity_scoring/'
CODE = {
    'manuscript_analyses/figure_scripts/fig_3_overlap_and_bar.R':
        'b4f96f6456f5b7017c97ef079e8ff6a3cfcfcffd98c1a3d2a9c893d79bd6f089',
    HELPERS + 'matrix_comparison_utils.R':
        '08f370d7161538fa4c19cc10b93cc2f2087764830a616dea6610b51f06bf11de',
    HELPERS + 'paired_matrix_comparison_utils.R':
        'ba1ae33b22eca581dec03827cb96b67d5c600950fab148bae703323acac50c4e',
    HELPERS + 'evaluateSimR2.R':
        '0f3f6d959c96e7af9e6476086c860b713ecc62a300eec7b649bd3618469aa9f1',
}
# Each tuple gives the reported U and V export digests, respectively.
TABLES = {
    ('finngen', True): (
        '33c81b74c2b225d77d299c023b98b5f610b828bcedddc21ec68c50f437e67881',
        'fe63516790442ff2321a34a5b8daf0a7e74d9b9444f4b3dcc9333c7a90810d33'),
    ('ukbb', True): (
        'ae5adbc381c44fa0a9d68ccc64e1ce4c6da3943c0262d038a6031f07f08ab6b4',
        '8bf52030d8beb35af01bf7abe2527946dbfa1da04e7c925ad3b65816cab2a90f'),
    ('finngen', False): (
        '500ad326e5c107f645c811b440b474aca87b8a4d1308061876b4748e82694835',
        '5a78d77eb55bdf6400219e0d7c4193788e503ee831baea5445161774741e1e01'),
    ('ukbb', False): (
        '945fc2d485afdbfdf5e8921c0ef7825e3996806f437c79601eccf48ea2f6758a',
        'b075a0173f8474b6b99b34f9f3e415f0dd2a689f5c26ea93b2e51fff92fe9dd2'),
}


def sources():
    """Return relative path to digest mapping for all 12 pinned files."""
    files = dict(CODE)
    for (cohort, adjusted), digests in TABLES.items():
        for table, sha in zip(('loadings', 'factors'), digests):
            files[_table(cohort, adjusted, table)] = sha
    return files


def _table(cohort, adjusted, table):
    suffix = '' if adjusted else '_no_covar'
    return (f'results/{cohort}_benchmark_2/conservative_1e-5/covar_influence/'
            f'BIC-sklearn_eBIC_K-41{suffix}latent.{table}.txt')


def _read(key, sha, source):
    if source is not None:
        data = (Path(source) / key).read_bytes()
    else:
        request = urllib.request.Request(ROOT + key, headers={'User-Agent': 'OmicsMatic statistical comparison'})
        with urllib.request.urlopen(request, timeout=90) as response:
            data = response.read(2_000_001)
            if len(data) > 2_000_000:
                raise ValueError(f'P244 file exceeds the expected size limit: {key}')
    if hashlib.sha256(data).hexdigest() != sha:
        raise ValueError(f'P244 file differs from the pinned export: {key}')
    return data


def _load(raw):
    rows = [s.split() for s in raw.splitlines()[1:]]
    ids = [r[0] for r in rows]
    matrix = np.array([r[1:] for r in rows], dtype=float)
    # R scale(center=FALSE) divides by sqrt(sum(x^2)/(n-1)).
    scale = np.sqrt(np.sum(matrix**2, axis=0) / (len(ids)-1))
    if np.any(scale <= 0) or not np.isfinite(scale).all():
        raise ValueError('P244 invalid numerical column')
    return ids, matrix / scale


def _correlations(x, y):
    """Pearson matrix. Padded constant columns contribute zero to the matching criterion."""
    centered = x - x.mean(axis=0)
    other = y - y.mean(axis=0)
    denom = np.outer(np.linalg.norm(centered, axis=0), np.linalg.norm(other, axis=0))
    return np.divide(centered.T @ other, denom, out=np.zeros_like(denom), where=denom > 0)


def _flattened(x, y, order, signs):
    return float(np.corrcoef(x.ravel(order='F'), (y[:, order] * signs).ravel(order='F'))[0, 1])


def _scores(x, y, orders, signs):
    """All signed permutations of the last five columns, using Pearson sufficient statistics."""
    centered = x - x.mean()
    cross = centered.T @ y
    covariance = (cross[np.arange(5), orders] * signs).sum(axis=1)
    sums = (y.sum(axis=0)[orders] * signs).sum(axis=1)
    ss = (y*y).sum() - sums**2 / y.size
    return covariance / np.sqrt((centered*centered).sum() * ss)


def _align(ref, alt):
    size = ref[0].shape[1]
    ru, rv = (_correlations(x, y) for x, y in zip(ref, alt))
    score = (ru + rv)**2
    order = np.full(size, -1)
    signs = np.zeros(size)
    # Follow the greedy criterion down to the five-column exact search.
    for step in range(size-5):
        i, j = np.unravel_index(np.argmax(score.ravel(order='F')), score.shape, order='F')
        if score[i, j] <= 0 or (step == 0 and np.sign(ru[i, j]) != np.sign(rv[i, j])):
            raise ValueError('Unexpected P244 greedy alignment condition')
        order[i] = j
        signs[i] = np.sign(ru[i, j] if abs(ru[i, j]) >= abs(rv[i, j]) else rv[i, j])
        score[i, :] = score[:, j] = 0

    rx = np.flatnonzero(order < 0)
    ry = np.setdiff1d(np.arange(size), order)
    perms = np.repeat(list(permutations(range(5))), 32, axis=0)
    flips = np.tile(list(product((1, -1), repeat=5)), (120, 1))[:, ::-1]
    tail = sum(_scores(x[:, rx], y[:, ry], perms, flips) for x, y in zip(ref, alt))
    best = np.argmax(tail**2)
    order[rx] = ry[perms[best]]
    signs[rx] = flips[best]
    # Resolve the arbitrary global sign of the final block against the rest.
    direct = [_flattened(x, y, order, signs) for x, y in zip(ref, alt)]
    signs[rx] *= -1
    reverse = [_flattened(x, y, order, signs) for x, y in zip(ref, alt)]
    return reverse if sum(reverse)**2 > sum(direct)**2 else direct


def check(source=None):
    """Read pinned public URLs or a mirror at source/<repository-relative paths>."""
    pins = sources()
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {k: pool.submit(_read, k, sha, source) for k, sha in pins.items()}
        raw = {k: j.result() for k, j in jobs.items()}
    bands, sizes = [], []
    for adjusted, width, other in ((True, 13, 12), (False, 19, 17)):
        ref, alt = [], []
        for kind, count in (('loadings', 1663), ('factors', 42)):
            keys, x = _load(raw[_table('finngen', adjusted, kind)])
            keys_b, y = _load(raw[_table('ukbb', adjusted, kind)])
            if keys != keys_b or x.shape != (count, width) or y.shape != (count, other):
                raise ValueError('P244 row labels or dimensions changed')
            ref.append(x)
            alt.append(np.pad(y, ((0, 0), (0, width-other))))
        bands.append(_align(ref, alt))
        sizes.append([int(x.size) for x in ref])

    comparisons = []
    for j, name in enumerate(('U', 'V')):
        r1, r2 = (v[j] for v in bands)
        n1, n2 = (v[j] for v in sizes)
        z = (np.arctanh(r1)-np.arctanh(r2)) / np.sqrt(1/(n1-3)+1/(n2-3))
        comparisons.append(dict(id='P244_' + name, r1=r1, n1=n1, r2=r2, n2=n2,
                                reported_p=5.8e-7 if j == 0 else None,
                                reference_z=float(z), reference_p=float(norm.sf(z))))
    u = comparisons[0]
    match = (round(u['r1'], 2) == 0.62 and round(u['r2'], 2) == 0.59
             and float(format(u['reference_p'], '.2g')) == 5.8e-7)
    return dict(comparisons=comparisons, alternative='greater', test='fisher1925',
                article='https://doi.org/10.1016/j.ajhg.2025.07.003',
                article_U=dict(r1=0.62, r2=0.59, p=5.8e-7, matches_at_printed_precision=match),
                sources=[dict(path=k, url=ROOT+k, sha256=h, bytes=len(raw[k])) for k, h in pins.items()],
                caveat='Uses released text tables instead of the original RData objects. Sample sizes '
                       'count flattened, padded entries. The authors caution that the two estimates '
                       'are not entirely independent.')


if __name__ == '__main__':
    import json
    import sys
    print(json.dumps(check(sys.argv[1] if len(sys.argv) > 1 else None), indent=2, allow_nan=False))
