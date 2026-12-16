"""Compare R008 Figure 2 source proportions to the archived author tables."""
import zipfile
import csv
import collections
import re
from pathlib import Path
import xml.etree.ElementTree as E

def tables(path):
    namespace='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
    result={}
    with zipfile.ZipFile(path) as z:
        strings=[''.join(node.itertext()) for node in E.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
        names=[n.get('name') for n in E.fromstring(z.read('xl/workbook.xml')).iter(namespace+'sheet')]
        for i,name in enumerate(names,1):
            records=[]
            for row in E.fromstring(z.read(f'xl/worksheets/sheet{i}.xml')).iter(namespace+'row'):
                fields={}
                for c in row.iter(namespace+'c'):
                    col=re.match('[A-Z]+',c.get('r')).group()
                    value=c.findtext(namespace+'v','')
                    if c.get('t')=='s':value=strings[int(value)]
                    elif c.get('t')=='inlineStr':value=''.join(c.find(namespace+'is').itertext())
                    if value!='':fields[col]=value
                if fields:records.append(fields)
            result[name]=records
    return result

import argparse
import hashlib
import io
import json

def publication(directory):
    book = next(directory.glob('*MOESM6_ESM.xlsx'))
    code = directory / 'code.zip'
    worksheets = tables(book)
    output = {}
    with zipfile.ZipFile(code) as z:
        for suffix,tissue in [('c','Tumor'),('d','Stroma')]:
            head,*src = worksheets['source_data_Figure_2' + suffix]
            key = next(n for n in z.namelist() if n.endswith('/' + tissue + '_Cell_Prop_4.csv'))
            csv_rows = list(csv.DictReader(io.StringIO(z.read(key).decode('utf-8-sig'))))
            csv_by_id = {(r[''],r['TMA']):r for r in csv_rows}
            assert len(csv_by_id) == len(csv_rows) == len(src)
            assert set(csv_by_id) == {(r['A'],r['B']) for r in src}
            start = list(head).index('V')
            cols = [(col,name.replace('Stroma (fibroblasts)','Stroma')) for col,name in list(head.items())[start:]]
            assert len(cols) == 16
            differences = {name:[] for col,name in cols}
            for r in src:
                other = csv_by_id[r['A'],r['B']]
                for col,name in cols:
                    differences[name].append(abs(float(r[col])-float(other[name])))
            whole = [delta for deltas in differences.values() for delta in deltas]
            vectors = [[float(r[col]) for col,_ in cols] for r in src]
            split = {}
            for part in ('ef' if suffix=='c' else 'gh'):
                hd,*sample = worksheets['source_data_Figure_2' + part]
                colidx = {v.replace('\u00a0',' '):k for k,v in hd.items()}
                vec = [[float(r[colidx[name]]) if r.get(colidx[name]) else 0.0 for _,name in cols] for r in sample]
                subgroup = '4301' if part in 'fh' else 'YTMA_471'
                ref = [vector for row,vector in zip(src,vectors) if row['B']==subgroup]
                common = {}
                for nd in (3,6,8):
                    def count(pool):
                        return collections.Counter(tuple(round(x,nd) for x in v) for v in pool)
                    common[str(nd)] = sum((count(ref)&count(vec)).values())
                split[part] = dict(rows=len(sample),cohort=subgroup,cohort_rows=len(ref),
                    matching_vectors_by_decimal_places=common,
                    empty_proportion_cells=sum(not r.get(colidx[name]) for r in sample for _,name in cols))
            output['Figure2'+suffix] = dict(compartment=tissue,comparisons=len(whole),
                nonidentical_values=sum(x!=0 for x in whole),max_abs_difference=max(whole),within_1e_minus_8=sum(x<=1e-8 for x in whole),
                core_rows=len(src),phenotypes=len(cols),cohort_rows=dict(collections.Counter(r['B'] for r in src)),
                cell_type_max_abs={k:max(v) for k,v in differences.items()},cohort_panels=split)
    return dict(primary_doi='10.1038/s41588-025-02351-7',sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (book,code)},results=output)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('output',type=Path)
    a=parser.parse_args()
    a.output.write_text(json.dumps(publication(a.directory),indent=2)+'\n')
