"""Compare OmicsMatic with the two authors' U2OS well summaries, independently checking included object identities."""
import argparse
import csv
import hashlib
import json
import statistics
import subprocess
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

AREA='Cells - Morphology_Nucleus Area [µm²]'
PLATE='MW00923052901'


def run(args):
    args.work.mkdir(parents=True,exist_ok=False)
    refpath=Path(__file__).resolve().parents[3]/'docs/literature/harmony-imaging/REFERENCE-COMPARISON.json'
    refs=json.loads(refpath.read_bytes())
    required=args.complete_columns.read_text(encoding='utf8').splitlines()
    assert len(required)==len(set(required))==861
    with args.exclude_wells.open(encoding='utf8',newline='') as h:
        wells={(r['Row'],r['Column']) for r in csv.DictReader(h,delimiter='\t') if r['plate']==PLATE}
    assert len(wells)==7 and ('1','1') in wells
    result={'input_sha256':hashlib.sha256(args.input.read_bytes()).hexdigest(),
            'complete_columns_sha256':hashlib.sha256(args.complete_columns.read_bytes()).hexdigest(),
            'exclude_wells_sha256':hashlib.sha256(args.exclude_wells.read_bytes()).hexdigest(),'reference_comparison_sha256':hashlib.sha256(refpath.read_bytes()).hexdigest(),'checks':{}}
    with args.jar.open('rb') as h:result['jar_sha256']=hashlib.file_digest(h,'sha256').hexdigest()
    with args.input.open(encoding='utf-8-sig',newline='') as data:
        reader=csv.reader(data,delimiter='\t')
        for header in reader:
            if 'Row' in header and 'Column' in header:break
        else:raise ValueError('No original header')
        selected=dict()
        for idx,r in enumerate(reader,reader.line_num+1):
            row=dict(zip(header,r))
            if (row['Row'],row['Column']) in wells or row['Plane']!='1':continue
            if any(row[k] in ('','NaN','NA','N/A','.') for k in required):continue
            selected[idx]=(row['Column'],Decimal(row[AREA]))
    for case,minimum,maximum,author in [('no-nucleus-filter','0',None,{'2':(1840,'264.088'),'3':(1976,'256.8405')}),
                                         ('nuclear-area-120-1000','120','1000',{'2':(1733,'268.684'),'3':(1842,'261.967')})]:
        dest=args.work/case
        cmd=[str(args.java),'-jar',str(args.jar),'harmony-imaging','export','--input',str(args.input),'--metric',AREA,
             '--complete-columns',str(args.complete_columns),'--exclude-wells',str(args.exclude_wells),'--exclusion-plate',PLATE,
             '--plane','1','--range-column',AREA,'--min',minimum,'--out',str(dest),'--no-log','--no-config']
        if maximum is not None:cmd.extend(('--max',maximum))
        subprocess.run(cmd,check=True)
        expected_ids=[idx for idx,(_,v) in selected.items() if v>=Decimal(minimum) and (maximum is None or v<=Decimal(maximum))]
        with (dest/'observations.tsv').open(encoding='utf8',newline='') as h:
            rows=list(csv.DictReader(h,delimiter='\t'))
        assert [int(r['source_record']) for r in rows]==expected_ids
        values=defaultdict(list)
        for idx,r in zip(expected_ids,rows):
            column,area=selected[idx]
            assert (r['Row'],r['Column'],r['Plane'],Decimal(r[AREA]))==('1',column,'1',area)
            values[column].append(area)
        with (dest/'summary.tsv').open(encoding='utf8',newline='') as h:summaries=list(csv.DictReader(h,delimiter='\t'))
        assert len(summaries)==2
        out={}
        for summary in summaries:
            col=summary['Column']
            count,median=author[col]
            source_group='complete' if maximum is None else 'area120to1000'
            author_row=refs['groups'][source_group]['A'+col.zfill(2)]
            assert author_row['released_NumberCells']==count and Decimal(str(author_row['released_median']))==Decimal(median)
            assert len(values[col])==int(summary['n'])==count
            assert statistics.median(values[col])==Decimal(summary['median'])==Decimal(median)
            out['A'+col.zfill(2)]={'cells':count,'median_nuclear_area_um2':median}
        result['checks'][case]={'matched_object_ids':len(expected_ids),'matched_author_wells':out}
    (args.work/'comparison.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('java','jar','input','complete-columns','exclude-wells','work'):p.add_argument('--'+k,type=Path,required=True)
    run(p.parse_args())
