"""Independently compare a packaged Harmony projection against the original delimited measurements.

Use --layout harmony for instrument exports or --layout table for deposited author tables.
Supply a new --work, a UTF-8 --metrics file with one exact source column name per line,
and optionally --group-by and --positive-at-least.
"""
import argparse
import csv
import gzip
import hashlib
import json
import statistics
import subprocess
from collections import defaultdict
from contextlib import contextmanager
from decimal import Decimal, localcontext
from io import TextIOWrapper
from pathlib import Path


@contextmanager
def text_input(path):
    with path.open('rb') as raw:
        marker = raw.read(2)
        raw.seek(0)
        stream = gzip.GzipFile(fileobj=raw) if marker==b'\x1f\x8b' else raw
        mark = stream.read(3)
        stream.seek(0)
        encoding = 'utf-16' if mark[:2] in (b'\xff\xfe',b'\xfe\xff') else 'utf-8-sig'
        with TextIOWrapper(stream,encoding=encoding,newline='') as text:
            yield text


def decimals(raw):
    txt=raw.strip()
    return None if txt in ('','NA','N/A','NaN','.') else Decimal(txt)


def verify(args):
    metrics=args.metrics.read_text(encoding='utf-8').splitlines()
    args.work.mkdir(parents=True,exist_ok=False)
    dest=args.work/'packaged'
    cmd=[str(args.java),'-jar',str(args.jar),'harmony-imaging','export','--input',str(args.input),
         '--layout',args.layout,'--delimiter',args.delimiter,'--metrics',str(args.metrics),'--out',str(dest),
         '--no-log','--no-config']
    if args.group_by is not None: cmd.extend(('--group-by',args.group_by))
    if args.positive_at_least is not None: cmd.extend(('--positive-at-least',str(args.positive_at_least)))
    subprocess.run(cmd,check=True)
    grouped=defaultdict(lambda:defaultdict(list))
    count=0
    with text_input(args.input) as original,(dest/'observations.tsv').open(encoding='utf-8',newline='') as projected:
        reader=csv.reader(original,delimiter='\t' if args.delimiter=='tab' else ',')
        observed=csv.DictReader(projected,delimiter='\t')
        for header in reader:
            if not any(header): continue
            if args.layout=='table' or {'Row','Column'}<=set(header):break
        else:raise ValueError('Original measurement header absent')
        groups=([v.strip() for v in args.group_by.split(',')] if args.group_by is not None else
                [k for k in ('Row','Column','Timepoint','Plane') if k in header and args.layout=='harmony'])
        for row in reader:
            if not row or row==['']:continue
            count+=1
            actual=next(observed)
            source=dict(zip(header,row))
            assert all(source[k]==v for k,v in actual.items() if k!='source_record'), (count,actual)
            key=tuple(source[k] for k in groups)
            for metric in metrics: grouped[key][metric].append(decimals(source[metric]))
        assert next(observed,None) is None
    with (dest/'summary.tsv').open(encoding='utf-8',newline='') as stream:
        seen=set()
        for actual in csv.DictReader(stream,delimiter='\t'):
            key=tuple(actual[k] for k in groups)
            metric=actual['metric']
            assert (key,metric) not in seen
            seen.add((key,metric))
            values=grouped[key][metric]
            finite=[v for v in values if v is not None]
            expected={'n_rows':len(values),'n':len(finite),'missing':len(values)-len(finite)}
            with localcontext() as c:
                c.prec=50
                expected.update(sum=sum(finite) if finite else None,mean=statistics.mean(finite) if finite else None,
                                median=statistics.median(finite) if finite else None,min=min(finite,default=None),max=max(finite,default=None))
                positives=None if args.positive_at_least is None else sum(v>=args.positive_at_least for v in finite)
                expected.update(positive=positives,positive_fraction=None if positives is None or not finite else Decimal(positives)/len(finite))
                for k,x in expected.items():
                    if x is None: assert actual[k]=='NA',(k,actual[k])
                    else:
                        ref=Decimal(x)
                        assert abs(Decimal(actual[k])-ref)<=max(abs(ref),Decimal(1))*Decimal('1e-32'),(key,metric,k,actual[k],ref)
        assert len(seen)==len(grouped)*len(metrics)
    def sha(path):
        with path.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
    result=dict(input_sha256=sha(args.input),jar_sha256=sha(args.jar),metrics=metrics,group_columns=groups,
                source_rows_matched=count,source_metric_cells_matched=count*len(metrics),groups_matched=len(grouped),
                metric_summaries_matched=len(seen),summary_sha256=sha(dest/'summary.tsv'))
    (args.work/'comparison.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('java','jar','input','metrics','work'):p.add_argument('--'+k,required=True,type=Path)
    p.add_argument('--layout',choices=['harmony','table'],default='harmony')
    p.add_argument('--delimiter',choices=['tab','comma'],default='tab')
    p.add_argument('--group-by')
    p.add_argument('--positive-at-least',type=Decimal)
    verify(p.parse_args())
