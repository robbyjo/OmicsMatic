"""R031 numerical comparison from digest-verified public S2, S4 and S9 workbooks.

Only anonymous scalar tables leave this parser. No study coordinates, personal
labels, or original sample identifiers are passed to the CLI or written to disk.
"""
import csv
from collections import Counter, defaultdict
from contextlib import closing
from io import BytesIO
import math
import re
from statistics import mean, median, pvariance, variance

from openpyxl import load_workbook


def _write(path, header, rows):
    with path.open('x', encoding='utf-8', newline='') as handle:
        table = csv.writer(handle, delimiter='\t', lineterminator='\n')
        table.writerow(header.split())
        table.writerows(rows)
    return path


def _read(path):
    with path.open(encoding='utf-8', newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def _error(row, column, expected):
    actual = float(row[column])
    if not math.isclose(actual, expected, rel_tol=2e-13, abs_tol=1e-12):
        raise AssertionError(f'R031 mismatch in {column} ({actual} vs {expected})')
    return abs(actual - expected)


def _groups(data, root, run):
    # Sheet1 uses merged cells for both cohort and participant. The paper's
    # Results section on disturbed spermatogenesis excludes every fraction
    # of CZ-1, written CZ1 in S2. Require a unique match after punctuation
    # normalization and all three fractions. Never assume a row position.
    summaries = defaultdict(list)
    rows = []
    blocks = defaultdict(set)
    with closing(load_workbook(BytesIO(data), read_only=True, data_only=True)) as book:
        sheet = book['Sheet1']
        header, = sheet.iter_rows(min_row=3, max_row=3, values_only=True)
        assert header[:3] == ('Group', 'Patient', 'Sample') and header[9] == 'Mean methylation'
        cohort = block = None
        for row in sheet.iter_rows(min_row=4, max_col=10, values_only=True):
            if not any(v is not None for v in row):
                continue
            if row[0]:
                cohort = row[0]
                block = None
            if row[1]:
                block = re.sub('[- ]', '', row[1])
                assert cohort in ('CTR', 'CZ') and re.fullmatch(cohort + '[123]', block)
                assert block not in blocks
            group, value = row[2], row[9]
            assert block is not None and group not in blocks[block] and 0 <= value <= 1
            blocks[block].add(group)
            include = block != 'CZ1'
            summaries[cohort, group].append((value, include))
            rows.append((cohort, group, f's{len(rows)+1}', value, int(include)))
    common = {'Undiff', 'Diff', '4C'}
    assert len(blocks) == 6 and blocks.get('CZ1') == common
    for key, labels in blocks.items():
        assert labels == (common if key.startswith('CZ') else common | {'1C'})
    assert len(rows) == 21 and sum(row[-1] for row in rows) == 18

    path = _write(root / 'groups.tsv', 'cohort group sample value include', rows)
    dest = run('groups', path)
    expected, errors = {}, []
    for key, observations in summaries.items():
        all_values = [v for v, _ in observations]
        retained = [v for v, keep in observations if keep]
        expected[key] = dict(rows=len(all_values), retained=len(retained), mean=mean(all_values),
                             range=max(all_values)-min(all_values), retained_mean=mean(retained),
                             retained_range=max(retained)-min(retained))
    remaining = set(expected)
    for row in _read(dest / 'groups.tsv'):
        key = row['cohort'], row['group']
        remaining.remove(key)
        errors.extend(_error(row, k, v) for k, v in expected[key].items())
    assert not remaining

    remaining = common | {'1C'}
    contrasts = {}
    for row in _read(dest / 'differences.tsv'):
        name = row['group']
        remaining.remove(name)
        if name == '1C':
            assert row['ctr_minus_cz'] == 'NA'
            continue
        delta = expected['CTR', name]['retained_mean'] - expected['CZ', name]['retained_mean']
        errors.append(_error(row, 'ctr_minus_cz', delta))
        contrasts[name] = delta
    assert not remaining
    return dict(rows=len(rows), retained=sum(r[-1] for r in rows), excluded=3,
                groups={f'{k[0]}_{k[1]}': v for k, v in expected.items()},
                retained_ctr_minus_cz=contrasts, numeric_checks=len(errors),
                max_java_error=max(errors))


def _normalize(text):
    return re.sub('[ _]', '', text)


def _contrasts(pins):
    for label, filename, sizes in [('S4', 'mmc5.xlsx', (64, 5212, 2720, 1516, 1001, 5487)),
                                    ('S9', 'mmc10.xlsx', (107, 144, 152))]:
        with closing(load_workbook(BytesIO(pins[filename]), read_only=True, data_only=True)) as book:
            overview, *sheets = book.worksheets
            table = {_normalize(r[0]): [float(str(x).replace(',', '.')) for x in r[1:7]]
                     for r in overview.iter_rows(min_row=4, values_only=True) if r[0]}
            assert len(table) == len(sheets) == len(sizes)
            for i, (sheet, count) in enumerate(zip(sheets, sizes, strict=True), 1):
                # Only columns D:H, I and P are used. Synthetic positions follow
                # the widths and share no coordinates with the original study.
                it = sheet.iter_rows(min_row=3, min_col=4, max_col=16, values_only=True)
                header = next(it)
                assert header[:6] == ('width', 'num_cpgs', 'diff', 'qValue', 'tool', 'length')
                assert header[-1] == 'mean_cov'
                rows = []
                for r in it:
                    width, sites, diff, q, tool, length = r[:6]
                    coverage = r[-1]
                    assert width == length + 1 and length >= 0
                    assert sites >= 5 and abs(diff) >= .2 and coverage >= 5
                    assert (tool == 'camel' and q == 'NA') or (tool == 'metilene' and 0 <= q <= .05)
                    rows.append((width, sites, diff, q, tool, length, coverage))
                assert len(rows) == count
                yield f'{label}_{i}', rows, table.pop(_normalize(sheet.title))
            assert not table


def _regions(pins, root, run):
    expected, rows, rounding = {}, [], []
    tools = Counter()
    sample_variance_mismatches = 0
    reported = ('mean', 'mean_abs', 'median', 'variance', 'min', 'max')
    position = 1
    for name, values, published in _contrasts(pins):
        counts = Counter(r[4] for r in values)
        tools.update(counts)
        changes = [r[2] for r in values]
        reference = dict(rows=len(values), selected=len(values),
                         positive=sum(x > 0 for x in changes), negative=sum(x < 0 for x in changes),
                         camel=counts['camel'], metilene=counts['metilene'], bsseq=0,
                         mean=mean(changes), mean_abs=mean(map(abs, changes)), median=median(changes),
                         variance=pvariance(changes), min=min(changes), max=max(changes),
                         mean_width=mean(r[0] for r in values), mean_length=mean(r[5] for r in values))
        expected[name] = reference, published
        for col, value in zip(reported, published, strict=True):
            rounding.append(abs(reference[col] - value))
        sample_variance_mismatches += abs(variance(changes) - published[3]) > .00005
        for width, sites, diff, q, tool, length, coverage in values:
            rows.append((name, 'A', position, position + length, sites, diff, q, tool, coverage))
            position += width + 1
    assert len(rows) == 16403 and tools == {'camel': 3733, 'metilene': 12670}
    assert len(rounding) == 54 and max(rounding) <= .00005 and sample_variance_mismatches == 5
    order = _write(root / 'order.tsv', 'axis', [('A',)])
    source = _write(root / 'regions.tsv',
                    'contrast axis start end num_cpgs diff qValue tool mean_cov', rows)
    dest = run('combine', source, '--order', str(order))
    for i, (row, control) in enumerate(zip(_read(dest / 'combined.tsv'), rows, strict=True), 1):
        name, axis, start, end, sites, diff, q, tool, coverage = control
        assert int(row['row']) == i and row['contrast'] == name and row['axis'] == axis
        assert (int(row['start']), int(row['end'])) == (start, end)
        assert int(row['width']) == end-start+1 and int(row['length']) == end-start
        assert int(row['num_cpgs']) == sites and row['tool'] == tool
        _error(row, 'diff', diff)
        _error(row, 'mean_cov', coverage)
        if q == 'NA':
            assert row['qValue'] == 'NA'
        else:
            _error(row, 'qValue', q)
        assert row['selected'] == 'true' and row['methods'] == 'unresolved'

    errors, published_errors = [], []
    remaining = set(expected)
    for row in _read(dest / 'contrasts.tsv'):
        name = row['contrast']
        remaining.remove(name)
        reference, published = expected[name]
        errors.extend(_error(row, k, v) for k, v in reference.items())
        published_errors.extend(abs(float(row[k]) - v)
                                for k, v in zip(reported, published, strict=True))
    assert not remaining and len(published_errors) == 54 and max(published_errors) <= .00005
    return dict(rows=len(rows), tools=dict(tools), five_sites=sum(r[4] == 5 for r in rows),
                contrasts={key: value[0] for key, value in expected.items()},
                published_checks=len(published_errors), max_rounding_error=max(rounding),
                max_java_published_error=max(published_errors), max_java_summary_error=max(errors),
                sample_variance_mismatches=sample_variance_mismatches,
                unresolved=len(rows), numeric_summary_checks=len(errors))


def study(pins, root, run):
    """Compare public summaries only. The caller verifies source digests."""
    if not __debug__:
        raise RuntimeError('Enable Python assertions to verify R031')
    return {'S2': _groups(pins['mmc3.xlsx'], root, run), 'S4_S9': _regions(pins, root, run)}
