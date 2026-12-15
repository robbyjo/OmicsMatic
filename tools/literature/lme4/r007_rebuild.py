"""Rebuild the donor regression from original chromosome-arm calls, QC metrics, and Table S1."""
import argparse, collections, csv, gzip, html, json, re, zipfile
from pathlib import Path
import xml.etree.ElementTree as ET


def notebook(archive):
    with zipfile.ZipFile(archive) as z:
        markup = z.read(next(n for n in z.namelist() if n.endswith('/clinical_associations.html'))).decode()
    records = []
    for text in re.findall(r'<script[^>]*type="application/json"[^>]*>(.*?)</script>', markup, re.S):
        x = json.loads(text).get('x', {})
        if 'data' in x and 'f_aneuploid' in x['container']:
            names = re.findall(r'<th>(.*?)</th>', x['container'])
            records = [dict(zip(names, values)) for values in zip(*x['data'])]
    blocks = [html.unescape(re.sub(r'<[^>]*>', '', b)) for b in
              re.findall(r'<pre[^>]*>\s*<code[^>]*>(.*?)</code>\s*</pre>', markup, re.S)]
    summary, = [b for b in blocks if 'Linear mixed model fit by REML' in b and 'Satterthwaite' in b]
    pattern = (r'^##\s+(\(Intercept\)|age|cell_typeLuminal|genotypeBRCA2|genotypeWT)\s+'
               r'(-?[\d.]+)\s+([\d.]+)\s+([\d.]+)\s+(-?[\d.]+)\s+([\d.]+)')
    fields = ('estimate', 'std_error', 'df', 'statistic', 'p_value')
    printed = {term: dict(zip(fields, map(float, vs))) for term, *vs in re.findall(pattern, summary, re.M)}
    assert len(printed) == 5 and records
    return records, printed


def clinical_age(archive):
    ns = {'s': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    with zipfile.ZipFile(archive) as z:
        strings = [''.join(e.itertext()) for e in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        sheet = ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
    values = []
    for row in sheet.findall('.//s:row', ns):
        cells = {}
        for cell in row.findall('s:c', ns):
            value = cell.findtext('s:v', None, ns)
            if value is not None:
                col = re.match(r'[A-Z]+', cell.get('r')).group()
                cells[col] = strings[int(value)] if cell.get('t') == 's' else value
        values.append(cells)
    id_col, = [k for k, v in values[0].items() if v == 'patient_id']
    age_col, = [k for k, v in values[0].items() if v == 'age']
    return {r[id_col]: float(r[age_col]) for r in values[1:] if r.get(id_col) and r.get(age_col)}


def rebuild(refs, ages, cutoff):
    counts = collections.Counter()
    cells = {}
    with gzip.open(refs / 'metrics.csv.gz', 'rt') as f:
        for v in csv.DictReader(f):
            if v['sample'] in ages and v['keep_cell'].upper() == 'TRUE' and v['cell_type1'] != 'Bulk':
                counts[v['sample']] += 1
                if v['n_aneuploid_arm'] not in ('', 'NA') and float(v['n_aneuploid_arm']) < 5:
                    cells[v['cell_id']] = (v['sample'], v['cell_type1'], v['genotype'])
    flags = {}
    arm_rows = 0
    with gzip.open(refs / 'cn_arm.csv.gz', 'rt') as f:
        for v in csv.DictReader(f):
            arm_rows += 1
            cell = v['cell_id']
            if cell not in cells or counts[cells[cell][0]] < cutoff:
                continue
            assert (v['sample'], v['cell_type1'], v['genotype']) == cells[cell]
            diff = float(v['state']) != float(v['ploidy_compare'])
            flags[cell] = flags.get(cell, False) or diff
    groups = collections.defaultdict(lambda: [0, 0])
    for cell, flag in flags.items():
        totals = groups[cells[cell]]
        totals[0] += 1
        totals[1] += int(flag)
    return {k: v for k, v in groups.items() if v[0] >= cutoff}, arm_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('references', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    refs, out = args.references, args.output
    out.mkdir(parents=True, exist_ok=True)
    displayed, printed = notebook(refs / 'author.zip')
    ages = clinical_age(refs / 'supp.xlsx')
    groups, arm_rows = rebuild(refs, ages, 300)
    rows = [r for r in displayed if r['cell_type'] != 'All cells']
    keys = [(r['sample'], r['cell_type'], r['genotype']) for r in rows]
    assert set(keys) == set(groups) and len(rows) == len(groups)
    max_delta = 0
    with (out / 'study.tsv').open('w') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['percentage_aneuploidy', 'age', 'cell_type', 'genotype', 'sample'])
        for r, key in zip(rows, keys):
            denominator, numerator = groups[key]
            assert numerator == int(r['n_aneuploid']) and denominator == int(r['n_cells'])
            value = 100 * numerator / denominator
            assert float(r['age']) == ages[key[0]]
            max_delta = max(max_delta, abs(value - r['f_aneuploid']))
            writer.writerow([value, ages[key[0]], key[1], key[2], key[0]])
    assert max_delta < 1e-10
    donors = collections.Counter(k[0] for k in keys)
    result = {'released_notebook_rows': len(displayed), 'model_rows': len(rows), 'donors': len(donors),
              'paired_donors': sum(v == 2 for v in donors.values()), 'cell_type_counts': dict(collections.Counter(k[1] for k in keys)),
              'arm_input_records': arm_rows, 'model_cell_denominator': sum(v[0] for v in groups.values()),
              'model_aneuploid_cells': sum(v[1] for v in groups.values()), 'maximum_notebook_response_difference': max_delta,
              'all_group_numerators_denominators_ages_and_factors_match': True, 'printed_fixed_effects': printed}
    (out / 'reconstruction.json').write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
