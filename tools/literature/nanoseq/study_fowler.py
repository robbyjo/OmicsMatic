"""Check the deposited P111 NanoSeq rates against independent publisher figure exports."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy.stats import kruskal, norm, rankdata


GROUPS = ('CROSS', 'ECX', 'EOX', 'FLOT', 'NT')


def workbook(sources, item):
    return load_workbook(sources / ('P111-MOESM%d.xlsx' % item), read_only=True, data_only=True)


def treatment(row, start):
    marked = [GROUPS[i] for i, cell in enumerate(row[start:start + 5])
              if getattr(cell, 'fill', None) and cell.fill.patternType == 'solid']
    if len(marked) != 1:
        raise ValueError('Expected one original group fill')
    return marked[0]


def check(pairs, tolerance):
    a = np.asarray(list(pairs), dtype=float)
    if a.ndim != 2 or a.shape[1] != 2 or not np.isfinite(a).all():
        raise ValueError('Expected paired finite rates')
    delta = np.abs(a[:, 0] - a[:, 1])
    return dict(values=len(a), exact=int((delta == 0).sum()), absolute_tolerance=tolerance,
                within_tolerance=int((delta <= tolerance + 1e-12).sum()),
                max_abs_difference=float(delta.max()))


def groups(sheet):
    a = list(sheet.values)
    return {str(label).replace('\xa0', ' '): [row[i] for row in a[2:] if isinstance(row[i], (int, float))]
            for i, label in enumerate(a[1])}


def paired_quantities(data, source, field, tolerance):
    return check((p for g in GROUPS for p in zip([v[field] for v in data[g]], source[g])), tolerance)


def analyze(sources):
    master = workbook(sources, 4)
    meta = {r[0].value: treatment(r, 11) for r in list(master['Table 2'].rows)[3:] if r[0].value}
    records = {g: [] for g in GROUPS}
    keyed = {}
    for r in list(master['Table 3'].rows)[2:]:
        if not r[0].value:
            continue
        name = r[0].value
        cohort = treatment(r, 2)
        assert name not in keyed and meta[name] == cohort
        record = dict(age=r[1].value, snv=r[7].value, indel=r[8].value, signature=[v.value for v in r[9:15]])
        records[cohort].append(record)
        keyed[name] = (cohort, record)
    assert len(meta) == 70 and len(keyed) == 69 and len(set(meta) - keyed.keys()) == 1
    figures = workbook(sources, 5)
    extended = workbook(sources, 11)
    fig1 = {k: groups(figures[k]) for k in ('1d', '1f')}
    ed = {k: groups(extended[k]) for k in ('ED1c', 'ED1e', 'ED1f', 'ED1h')}
    for g in GROUPS:
        assert all(len(z[g]) == len(records[g]) for z in [*fig1.values(), *ed.values()])
    comparisons = {}
    for k, field, tol in [('1d', 'snv', .005), ('1f', 'indel', .000005)]:
        comparisons['Fig' + k] = paired_quantities(records, fig1[k], field, tol)
    # The age plots omit identifiers. Compare ages and sorted rates within each treatment and age.
    for k, field, tol in [('ED1d', 'snv', .0000005), ('ED1g', 'indel', .000000005)]:
        vals = list(extended[k].values)
        pairs = []
        ages = []
        for j, g in enumerate(GROUPS, 1):
            filtered = sorted((r[0], r[j]) for r in vals[2:] if isinstance(r[j], (int, float)))
            assert len(filtered) == len(records[g])
            source = sorted((r['age'], r[field]) for r in records[g])
            for (source_age, value), (age, measurement) in zip(source, filtered):
                ages.append((source_age, age))
                pairs.append((value, measurement))
        comparisons[k] = check(pairs, tol)
        comparisons[k]['age'] = check(ages, 0)
    combined, ratios = [], []
    for g in GROUPS:
        combined.extend(zip(sorted(r['indel'] for r in records[g]),
                            sorted(i + d for i, d in zip(ed['ED1e'][g], ed['ED1f'][g]))))
        ratios.extend(zip(sorted(r['indel'] / r['snv'] for r in records[g]), sorted(ed['ED1h'][g])))
    comparisons['ED1e_plus_ED1f_vs_total_indel'] = check(combined, .000001)
    comparisons['ED1h_indel_SBS_ratio'] = check(ratios, .0000005)
    for n, key, idx in [(12, 'ED3_de_novo_signatures', [0, 1]), (13, 'ED4_deconvolved_signatures', [2, 3, 4, 5])]:
        matrix = list(workbook(sources, n).worksheets[0].values)
        starts = [i for i, col in enumerate(matrix[0]) if col in GROUPS]
        assert len(starts) == 5
        joins, pairs = set(), []
        for start in starts:
            for row in matrix[2:]:
                if not row[start - 1]:
                    continue
                name = row[start - 1]
                if name not in keyed:
                    raise ValueError('Unexpected signature record')
                group, record = keyed[name]
                assert name not in joins and group == matrix[0][start]
                joins.add(name)
                pairs.extend((record['signature'][ix], row[start + j]) for j, ix in enumerate(idx))
        comparisons[key] = dict(**check(pairs, .005), matched_ids=len(joins))
    # The figure caption defines circle sizes from each group's mean signature contributions.
    bubbles = []
    for g, signature, size in list(figures['1e'].values)[1:]:
        if g not in GROUPS:
            continue
        short = signature.replace(' ', '')
        j = ['SBS288A', 'SBS288B', 'SBS1', 'SBS5', 'SBS16', 'SBS40a'].index(short)
        mean = np.mean([r['signature'] for r in records[g]], axis=0)
        denom = sum(mean[:2]) if j < 2 else sum(mean[2:])
        bubbles.append((100 * mean[j] / denom, size))
    comparisons['Fig1e_group_mean_signature_percent'] = check(bubbles, 1e-10)
    reported = {'1d': [.017, .938, .839, .940, .97], '1f': [.0002, .572, .812, .795, .855]}
    tests = {}
    for k in ('1d', '1f'):
        levels = list(GROUPS) + ['UK normal']
        cohort = [fig1[k][s] for s in levels]
        all_values = np.concatenate(cohort)
        total = len(all_values)
        _, counts = np.unique(all_values, return_counts=True)
        variance = total * (total + 1) / 12 - np.sum(counts ** 3 - counts) / (12 * (total - 1))
        ranks = np.split(rankdata(all_values), np.cumsum([len(v) for v in cohort])[:-1])
        tests[k] = dict(kruskal_wallis_p=float(kruskal(*cohort).pvalue), versus_NT={})
        for j, raw_paper in zip([0, 1, 2, 3, 5], reported[k]):
            z = abs(ranks[j].mean() - ranks[4].mean()) / np.sqrt(variance * (1 / len(ranks[j]) + 1 / len(ranks[4])))
            raw = float(2 * norm.sf(z))
            tests[k]['versus_NT'][levels[j]] = dict(published=raw_paper, dunn_unadjusted=raw,
                                                    dunn_bonferroni_five=min(1., 5 * raw))
    return dict(enrolled=len(meta), retained=len(keyed), external_controls=len(fig1['1d']['UK normal']),
                groups={g: len(records[g]) for g in GROUPS}, source_table_rows=len(keyed),
                software_version=None, historical_refit=False, comparisons=comparisons,
                independent_tests=tests, median_deposited_duplex_coverage=float(np.median([v for g in GROUPS for v in ed['ED1c'][g]])),
                percent_comparison_basis='Group-mean proportions by signature type; figures have independent displayed precision.',
                controls='Same-participant esophageal muscle WGS; one failed normal excluded. Both NanoSeq and WGS read sets are under EGA controlled access.',
                scope='Published sample summaries and rank-based comparisons. Per-site caller inputs and historical PASS VCF files were not available in the displayed public tables.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sources', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    result = analyze(args.sources)
    with args.out.open('x') as fp:
        json.dump(result, fp, indent=2)
        fp.write('\n')
