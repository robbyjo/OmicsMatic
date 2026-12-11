"""Compare packaged BCL Convert reports with independent CSV and decimal calculations.

python verify_reports.py --java JAVA --jar OMICSMATIC.jar --references RESTORED_DIR --work NEW_DIR
"""
import argparse
import csv
import hashlib
import json
import subprocess
from decimal import Decimal
from pathlib import Path


def rows(path, delimiter=','):
    with path.open('r', encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        return reader.fieldnames, list(reader)


def total(group, key):
    if key not in group[0]:
        return None
    values = [r[key] for r in group]
    if any(s.strip() in ('', '.', 'NA') for s in values):
        return None
    return sum(int(n) for n in values)


def verify_group(group, actual):
    assigned = [r for r in group if r['SampleID'] != 'Undetermined']
    n = total(group, '# Reads')
    assigned_n = sum(int(r['# Reads']) for r in assigned)
    expected = {'source_rows': len(group), 'pf_reads': n, 'assigned_pf_reads': assigned_n,
                'undetermined_pf_reads': n-assigned_n, 'q30_pf_bases': total(group, '# of >= Q30 Bases (PF)')}
    for output, key in [('assigned_perfect_index_reads','# Perfect Index Reads'),
                        ('assigned_one_mismatch_index_reads','# One Mismatch Index Reads'),
                        ('assigned_two_mismatch_index_reads','# Two Mismatch Index Reads')]:
        expected[output] = total(assigned,key) if assigned else (0 if key in group[0] else None)
    for key, value in expected.items():
        assert actual[key] == ('NA' if value is None else str(value)), (actual['level'],actual['id'],key,actual[key],value)
    if n:
        delta = abs(Decimal(actual['assigned_fraction']) * n - assigned_n)
        assert delta < Decimal('1e-15'), (actual,delta)
    else:
        assert actual['assigned_fraction']=='NA'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('java', 'jar', 'references','work'):
        parser.add_argument('--'+key, required=True, type=Path)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=False)
    files = sorted(args.references.rglob('Demultiplex_Stats.csv'))
    assert len(files)==7
    with args.jar.open('rb') as stream:
        receipt = {'jar_sha256': hashlib.file_digest(stream,'sha256').hexdigest(), 'cases': {}}
    for i, source in enumerate(files):
        dest = args.work/f'report-{i}'
        subprocess.run([str(args.java),'-jar',str(args.jar),'bcl-convert','report','--input',str(source),
                        '--out',str(dest),'--no-log','--no-config'],check=True)
        head, data = rows(source)
        out_head, projected = rows(dest/'rows.tsv','\t')
        assert out_head==head and projected==data
        group_rows = {('run','all'):data}
        for r in data:
            for level,k in [('lane','Lane'),('sample','SampleID')]:
                group_rows.setdefault((level,r[k]),[]).append(r)
        _, summaries = rows(dest/'summary.tsv','\t')
        assert len(summaries)==len(group_rows)
        for result in summaries:
            verify_group(group_rows.pop((result['level'],result['id'])),result)
        assert not group_rows
        run = next(row for row in summaries if row['level']=='run')
        receipt['cases'][source.relative_to(args.references).as_posix()] = {
            'input_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
            'source_rows_verified': len(data), 'original_fields_verified': len(head)*len(data),
            'summary_rows_verified': len(summaries), 'run_pf_reads': int(run['pf_reads']),
            'run_assigned_pf_reads': int(run['assigned_pf_reads']), 'run_undetermined_pf_reads': int(run['undetermined_pf_reads'])}
    (args.work/'comparison.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    print('Matched',sum(v['source_rows_verified'] for v in receipt['cases'].values()),'source rows and',
          sum(v['summary_rows_verified'] for v in receipt['cases'].values()),'summary rows in seven BCL Convert reports')


if __name__=='__main__':
    main()
