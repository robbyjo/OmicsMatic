"""Check the packaged candidate review against the DRAGEN 3.7 manual and threshold controls.

Usage: python verify_trio.py --java JAVA --jar OMICSMATIC.jar --work NEW_DIRECTORY
"""
import argparse
import csv
import hashlib
import itertools
import json
import re
import subprocess
import urllib.request
from decimal import Decimal
from html.parser import HTMLParser
from pathlib import Path

MANUAL = ("https://support.illumina.com/content/dam/illumina-support/help/"
          "Illumina_DRAGEN_Bio_IT_Platform_v3_7_1000000141465/Content/SW/Informatics/Dragen/DeNovo_SmallVariant_fDG.htm")
HEADER = ('##fileformat=VCFv4.2\n##INFO=<ID=MAXAF,Number=A,Type=Float,Description="External population frequency">\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tChild\tParent1\tParent2\n')


class Example(HTMLParser):
    def __init__(self):
        super().__init__()
        self.lines = []
        self.recording = False

    def handle_starttag(self, tag, attrs):
        if tag == 'p':
            self.recording = dict(attrs).get('class') == 'Code'
            if self.recording:
                self.lines.append('')

    def handle_data(self, data):
        if self.recording:
            self.lines[-1] += data

    def handle_endtag(self, tag):
        if tag == 'p':
            self.recording = False


def manual_example():
    with urllib.request.urlopen(MANUAL, timeout=50) as stream:
        page = stream.read()
    parser = Example()
    parser.feed(page.decode('utf-8-sig'))
    locus, _, fmt, child, joined_parents = [s.strip() for s in parser.lines if s.strip()]
    assert locus.split() == ['1', '16355525.', 'G', 'A', '34.46', 'PASS']
    # The guide prints both parental samples on a single HTML line. Use only
    # explicitly visible fields. DN and DQ are read on the child only.
    parents = re.split(r'(?=0/0:)', joined_parents)
    assert parents[0] == '' and len(parents) == 3
    keys = fmt.split(':')
    kept = ['GT', 'AD', 'DP', 'GQ', 'FT', 'DN', 'DQ']
    def project(sample, is_child):
        fields = sample.split(':')
        return ':'.join(fields[keys.index(k)] if (is_child or k not in ('DN', 'DQ')) else '.' for k in kept)
    line = ['1', '16355525', '.', 'G', 'A', '34.46', 'PASS', '.', ':'.join(kept),
            project(child, True), project(parents[1], False), project(parents[2], False)]
    assert line[9].endswith(':DeNovo:0.6737')
    return line, hashlib.sha256(page).hexdigest()


def controls():
    for i, (qual, dq, depth, gq, ab, ft, af) in enumerate(itertools.product(
            ['29', '30', '31'], ['2', '2.01'], [9, 10], [19, 20],
            [0, 1], ['PASS', '.'], ['.', '0.00099', '0.001', '0.00499', '0.005'])):
        parent = f'0/0:{20-ab},{ab}:10:20:{ft}:.:.'
        row = ['1', str(i+1), '.', 'G', 'A', qual, 'PASS', 'MAXAF='+af, 'GT:AD:DP:GQ:FT:DN:DQ',
               f'0/1:5,5:{depth}:{gq}:PASS:DeNovo:{dq}', parent, '0/0:20,0:10:20:PASS:.:.']
        qc_excluded = int(qual)<30 or Decimal(dq)<=2 or depth<10 or gq<20 or ab/20>=0.05
        expected = []
        for limit in (Decimal('0.001'), Decimal('0.005')):
            if qc_excluded:
                result = 'QC_FAILED'
            elif ft == '.':
                result = 'QC_UNASSESSED'
            elif af == '.':
                result = 'FREQUENCY_UNASSESSED'
            elif Decimal(af) >= limit:
                result = 'FREQUENCY_EXCLUDED'
            else:
                result = 'CANDIDATE'
            expected.append(result)
        yield row, expected


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ('java','jar','work'):
        ap.add_argument('--'+arg, required=True, type=Path)
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=False)
    example, digest = manual_example()
    cases = list(controls())
    vcf = args.work/'input.vcf'
    with vcf.open('w', encoding='utf-8', newline='\n') as handle:
        handle.write(HEADER)
        for row in [example] + [c[0] for c in cases]:
            handle.write('\t'.join(row)+'\n')
    summary = {'manual_url': MANUAL, 'manual_page_sha256': digest, 'threshold_panel_rows': len(cases),
               'manual_example': '1:16355525 G>A', 'manual_example_child_dq': '0.6737', 'profiles': {}}
    with args.jar.open('rb') as jar:
        summary['packaged_jar_sha256'] = hashlib.file_digest(jar, 'sha256').hexdigest()
    for j, profile in enumerate(('p208','p222')):
        dest = args.work/profile
        subprocess.run([str(args.java), '-jar', str(args.jar), 'dragen', 'trio-candidates',
                        '--input', str(vcf), '--out', str(dest), '--mother', 'Parent1', '--father', 'Parent2',
                        '--child', 'Child', '--profile', profile, '--maf-info', 'MAXAF','--no-config','--no-log'], check=True)
        with (dest/'audit.tsv').open(encoding='utf-8', newline='') as handle:
            audit = list(csv.DictReader(handle, delimiter='\t'))
        assert len(audit)==len(cases)+1
        assert (audit[0]['decision'], audit[0]['failed_checks'], audit[0]['unassessed_checks'])==('QC_FAILED','child_dq','.')
        counts = {}
        for row, (_, expected) in zip(audit[1:], cases):
            assert row['decision']==expected[j], (row['pos'],row['decision'],expected[j])
            counts[expected[j]]=counts.get(expected[j],0)+1
        with (dest/'candidates.tsv').open(encoding='utf-8', newline='') as handle:
            assert [r['record'] for r in csv.DictReader(handle,delimiter='\t')]==[r['record'] for r in audit if r['decision']=='CANDIDATE']
        summary['profiles'][profile] = counts
    print(json.dumps(summary, sort_keys=True, indent=2))
    (args.work/'comparison.json').write_text(json.dumps(summary, indent=2)+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
