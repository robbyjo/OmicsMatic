# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent checks of the R021 notebook H score summaries (cells 14–24).

The notebook uses unordered sets for top-five unions. Check the Java convention
of input order for ties and unions, with missing values excluded from ranking.
"""
import csv
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np
import pandas as pd


def _table(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.reader(f, delimiter='\t', quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        if not header or len(set(header)) != len(header) or any(not x.strip() for x in header):
            raise ValueError(f'{path.name} has an invalid header')
        rows = list(reader)
    for i, row in enumerate(rows, 2):
        if len(row) != len(header):
            raise ValueError(f'{path.name} line {i} has the wrong width')
    return header, rows


def _finite(text):
    if not re.fullmatch(r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?', text, re.ASCII):
        raise ValueError(f'Expected a decimal number, got {text!r}')
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f'Nonfinite value {text!r}')
    return value


def _scores(path):
    header, rows = _table(path)
    if not rows or header[0] != 'condition' or len(header) < 2:
        raise ValueError('Supply a nonempty wide score table beginning with condition')
    ids = [row[0] for row in rows]
    if len(set(ids)) != len(ids) or any(not re.fullmatch(r'.+_(KO|OE)', name) for name in ids):
        raise ValueError('Check duplicate identifiers and condition suffixes')
    values = [[np.nan if x in ('', 'NA') else _finite(x) for x in row[1:]] for row in rows]
    return pd.DataFrame(values, columns=header[1:], index=ids, dtype=float)


def _moments(frame, axis):
    mean = frame.mean(axis=axis)
    sd = frame.std(axis=axis, ddof=1)
    # Exact constants can have a spurious nonzero SD after floating-point summation.
    peak = frame.max(axis=axis)
    constant = peak.eq(frame.min(axis=axis))
    mean = mean.mask(constant, peak)
    sd = sd.mask(constant & (frame.count(axis=axis) > 1), 0.0)
    z = frame.sub(mean, axis=1-axis).div(sd.where(sd > 0), axis=1-axis)
    return mean, sd, peak, z


def _entropy(row):
    # Notebook H uses log of the shifted value. Python sum propagates missing cells.
    shifted = row - row.min() + 1e-12
    return -sum((shifted / shifted.sum()) * np.log(shifted))


def _compare(path, columns, expected, row_scales=None):
    header, rows = _table(path)
    if header != columns or len(rows) != len(expected):
        raise ValueError(f'{path.name} header or row count differs from expected')
    maximum = 0.0
    numeric = missing = 0
    for i, (observed, wanted) in enumerate(zip(rows, expected, strict=True)):
        for field, text, ref in zip(header, observed, wanted, strict=True):
            location = f'{path.name} line {i + 2} field {field}'
            if not isinstance(ref, (float, np.floating)):
                if text != str(ref):
                    raise ValueError(f'{location} expected {ref!r}, got {text!r}')
                continue
            if math.isnan(ref):
                if text != 'NA':
                    raise ValueError(f'{location} must be NA')
                missing += 1
                continue
            if not math.isfinite(ref) or text == 'NA':
                raise ValueError(f'{location} must have a finite score in both results')
            value = _finite(text)
            error = abs(value - float(ref))
            # Raw scores round-trip exactly. Scale moment tolerances to the input
            # magnitude so a tiny nonzero score cannot be replaced by a large floor.
            if path.name == 'top.tsv' or (row_scales is not None and field == 'max'):
                tolerance = 0.0
            elif row_scales is not None and field in ('mean', 'sd'):
                tolerance = 1e-12 * row_scales[i]
            else:
                tolerance = 1e-12 * (1.0 + abs(ref))
            if error > tolerance:
                raise ValueError(f'{location} expected {ref}, got {text}, error {error}')
            numeric += 1
            maximum = max(maximum, error)
    return dict(rows=len(rows), numeric_values=numeric, missing_values=missing, max_abs_error=maximum)


def _check_manifest(result, digest, totals):
    path = result / 'manifest.yaml'
    status = result / 'analysis-status.json'
    if not path.exists() and not status.exists():
        return False  # Direct calls to CellOracleSummary write only the five tables.
    outcome = 'completed' if totals['observed'] else 'NO_RESULT'
    if json.loads(status.read_text(encoding='utf-8')) != dict(status=outcome, exit_code=0):
        raise ValueError('Unexpected analysis status')
    text = path.read_text(encoding='utf-8')
    lines = text.splitlines()
    for key, value in [('operation', 'celloracle summarize'), ('analysis_status', outcome),
                       ('input_sha256', digest)]:
        if [s for s in lines if s.startswith(key + ':')] != [f'{key}: {value}']:
            raise ValueError(f'Unexpected manifest {key}')
    # The CLI emits a flat SnakeYAML map of integer counts, usually in flow style.
    blocks = re.findall(r'^totals:[ \t]*(?:\{([^{}]*)\}|((?:\n +\w+: \d+)+))', text, re.MULTILINE)
    if len(blocks) != 1:
        raise ValueError('Expected one totals map in manifest.yaml')
    flow, block = blocks[0]
    entries = flow.split(',') if flow else block.strip().splitlines()
    observed = {}
    for entry in entries:
        match = re.fullmatch(r'([a-z_]+):\s*([0-9]+)', entry.strip())
        if not match or match[1] in observed:
            raise ValueError('Malformed or duplicate manifest total')
        observed[match[1]] = int(match[2])
    if observed != totals:
        raise ValueError(f'Manifest totals differ from expected {totals}')
    return True


def verify_summary(scores: Path, result: Path) -> dict:
    """Check every summary table against the given score matrix or raise ValueError."""
    scores, result = Path(scores), Path(result)
    digest = hashlib.sha256(scores.read_bytes()).hexdigest()
    matrix = _scores(scores)
    n, width = matrix.shape
    observed = matrix.count(axis=1)
    mean, sd, peak, row_z = _moments(matrix, axis=1)
    entropy = matrix.apply(_entropy, axis=1)
    totals = dict(conditions=n, clusters=width, observed=int(observed.sum()),
                  missing=int(matrix.isna().sum().sum()), undefined_entropy=int(entropy.isna().sum()),
                  undefined_row_z=int((~sd.gt(0)).sum()), undefined_column_z=0,
                  tied_groups=0, cutoff_ties=0, insufficient_groups=0)
    top, selection = [], []
    keep = set()
    column_z = pd.DataFrame(np.nan, index=matrix.index, columns=matrix.columns)
    for mode in ('KO', 'OE'):
        group = matrix.loc[matrix.index.str.endswith('_' + mode)]
        chosen = set()
        for cluster in matrix.columns:
            available = group[cluster].dropna().sort_values(ascending=False, kind='stable')
            best = available.head(5)
            cutoff = len(available) > 5 and bool(available.iloc[4] == available.iloc[5])
            totals['cutoff_ties'] += int(cutoff)
            totals['tied_groups'] += int(cutoff or best.duplicated().any())
            totals['insufficient_groups'] += int(len(best) < 5)
            selection.append((mode, cluster, len(available), len(group) - len(available),
                              len(best), str(cutoff).lower()))
            for rank, (name, value) in enumerate(best.items(), 1):
                top.append((mode, cluster, rank, name, float(value)))
                chosen.add(name)
        keep.update(chosen)
        totals[mode.lower() + '_conditions'] = len(group)
        totals[mode.lower() + '_selected'] = len(chosen)
        selected = group.loc[group.index.isin(chosen)]
        _, col_sd, _, z = _moments(selected, axis=0)
        totals['undefined_column_z'] += int((~col_sd.gt(0)).sum())
        if not selected.empty:
            column_z.loc[selected.index] = z
    totals['ranked'] = len(top)

    summary = [(name, name[-2:], int(observed.at[name]), width - int(observed.at[name]),
                mean.at[name], sd.at[name], peak.at[name], entropy.at[name], str(name in keep).lower())
               for name in matrix.index]
    files = {}
    files['row-stats.tsv'] = _compare(
        result / 'row-stats.tsv',
        ['condition', 'mode', 'observed', 'missing', 'mean', 'sd', 'max', 'entropy', 'selected'],
        summary, matrix.abs().max(axis=1).fillna(0.0).tolist())
    files['selection.tsv'] = _compare(
        result / 'selection.tsv', ['mode', 'cluster', 'observed', 'missing', 'ranked', 'cutoff_tie'],
        selection)
    files['top.tsv'] = _compare(
        result / 'top.tsv', ['mode', 'cluster', 'rank', 'condition', 'score'], top)
    for filename, frame in [('row-z.tsv', row_z),
                            ('selected-z.tsv', column_z.loc[matrix.index.isin(keep)])]:
        files[filename] = _compare(result / filename, ['condition', *matrix.columns],
                                   list(frame.itertuples(index=True, name=None)))

    manifest_checked = _check_manifest(result, digest, totals)
    factors = len({name[:-3] for name in matrix.index})
    return dict(**totals, files=files, input_sha256=digest, manifest_checked=manifest_checked,
                max_abs_error=max(entry['max_abs_error'] for entry in files.values()),
                distinct_factor_labels=factors, article_reported_factors=485,
                article_caveat=f'This input contains {factors} distinct labels before the KO/OE suffix. '
                               'R021 reports 485 detected transcription factors. No labels were removed.',
                order='Stable input order breaks ties and orders each union. Notebook H uses a set.')
