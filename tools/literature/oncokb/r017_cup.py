"""Make the limited CUP published protein lookup for a separate observed-MAF control."""
import argparse
import collections
import csv
import hashlib
import json
import re
import shutil
import urllib.request
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

URL = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC13271982.1/Table_1.xlsx'
SHA = 'f923ddf011309cf3db8b85301012fb2ccbe2b81a9fce0357e4d335ab74834135'
NAMESPACE = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def position(protein):
    return re.sub('[A-Z]*$', '', protein[2:1000])


def load_sheet(path):
    with zipfile.ZipFile(path) as data:
        strings = [''.join(x.itertext()) for x in ET.fromstring(data.read('xl/sharedStrings.xml'))]
        rows = ET.fromstring(data.read('xl/worksheets/sheet1.xml')).findall('.//m:row', NAMESPACE)
        for row in rows:
            cells = {}
            for c in row:
                v = c.find('m:v', NAMESPACE)
                if v is not None and c.get('t')=='s':
                    cells[re.sub('[0-9]+','',c.get('r'))] = strings[int(v.text)]
            if row.get('r')=='2':
                assert [cells[x] for x in ('I','F','O')] == ['Gene','Genetic alteration','ONCOGENIC (OncoKB)']
            elif int(row.get('r'))>2:
                yield cells


def run(stage):
    workbook = stage/'cup-Table_1.xlsx'
    if not workbook.is_file():
        with urllib.request.urlopen(URL,timeout=60) as stream: workbook.write_bytes(stream.read())
    assert hashlib.sha256(workbook.read_bytes()).hexdigest()==SHA
    rows = list(load_sheet(workbook))
    positive = [r for r in rows if r.get('O') in ('Oncogenic','Likely Oncogenic')]
    pairs = {(r['I'],r['F']) for r in positive if r.get('I') and r.get('F','').startswith('p.')}
    projection = stage/'cup-positive-protein.tsv'
    if projection.exists():
        with projection.open() as f:
            independent = {(r['gene'],r['protein_change']) for r in csv.DictReader(f,delimiter='\t')}
        assert pairs==independent
    keys = {(g,position(h)) for g,h in pairs}
    out = stage/'forward-cup'
    out.mkdir(exist_ok=True)
    for name in ['samples.tsv','panels.tsv','genes.tsv','maf.tsv']:
        shutil.copyfile(stage/'forward'/name,out/name)
    with (out/'catalogue.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['gene','mut']);w.writerows(sorted(keys))
    ignored = {'Silent','Intron','RNA',"3'UTR","5'UTR","5'Flank","3'Flank",'IGR'}
    measured_keys=set(); measured_pairs=set(); hit=collections.Counter()
    with (out/'maf.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            g,h,c=r['Hugo_Symbol'],r['HGVSp_Short'],r['Variant_Classification']
            key=(g,position(h))
            if c not in ignored and key in keys:
                measured_keys.add(key);measured_pairs.add((g,h))
                hit['eligible_matched_rows']+=1
                if (g,h) in pairs:hit['source_exact_gene_protein_rows']+=1
                else:hit['additional_position_only_rows']+=1
                if c=='Missense_Mutation':hit['matched_missense_rows']+=1
    result=dict(publication='doi:10.3389/fmed.2026.1777582',dataset='doi:10.3389/fmed.2026.1777582.s001',
      source_URL=URL,source_SHA256=SHA,source_rows=len(rows),positive_source_rows=len(positive),
      source_rows_with_positive_label_and_protein=sum(r.get('F','').startswith('p.') for r in positive),
      source_classes=dict(collections.Counter(r['O'] for r in positive)),positive_source_consequences=dict(collections.Counter(r.get('J','') for r in positive)),
      distinct_positive_proteins=len(pairs),distinct_positive_genes=len({g for g,h in pairs}),distinct_converted_position_keys=len(keys),
      matched_test_keys=len(measured_keys),matched_test_proteins=len(measured_pairs),exact_matched_test_proteins=len(measured_pairs & pairs),
      row_matches=dict(hit),scope='Public cohort-specific protein labels. All positive variant classes included; no lookup expansion beyond the source R formatting rule. No new OncoKB classification assigned to a Zehir variant or patient.')
    (stage/'cup-source.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stage',type=Path);run(p.parse_args().stage)
