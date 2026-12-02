"""Compare original and packaged unseeded DEPICT runs by term identity."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median


def table(path,labels,pcolumn):
    raw=path.read_bytes()
    rows=csv.reader(raw.decode().splitlines(),delimiter='\t')
    header=next(rows)
    if header[pcolumn:pcolumn+2]!=['Nominal P value','False discovery rate']:
        raise ValueError('Unknown nominal P/FDR columns in '+str(path))
    result={}
    for row in rows:
        if len(row)!=len(header) or row[0] in result:
            raise ValueError('Duplicate or incomplete provider row in '+str(path))
        p=float(row[pcolumn])
        if not math.isfinite(p) or not 0<=p<=1:
            raise ValueError('Invalid nominal P for '+row[0])
        result[row[0]]=(p,row[pcolumn+1],row[1:pcolumn]+row[pcolumn+2:])
    if set(result)!=labels:
        raise ValueError('Result and source matrix identifiers differ')
    return result,hashlib.sha256(raw).hexdigest()


def compare(release,mode,original,fit):
    tissue=mode=='tissues'
    name='enrichment_'+('tissueenrichment' if tissue else 'genesetenrichment')+'.txt'
    if tissue:
        ref=release/'data/tissue_expression/GPL570EnsemblGeneExpressionPerTissue_DEPICT20130820_z_withmeshheader.txt'
        with ref.open() as stream:
            labels=set(stream.readline().rstrip('\r\n').split('\t')[1:])
    else:
        labels=set((release/'data/reconstituted_genesets/reconstituted_genesets_150901.binary.columns.txt').read_text().splitlines())
    if len(labels)!=(209 if tissue else 10968):
        raise ValueError('Incomplete reference axis')
    ref,h1=table(original/name,labels,4 if tissue else 2)
    actual,h2=table(fit/name,labels,4 if tissue else 2)
    if any(ref[k][2]!=actual[k][2] for k in labels):
        raise ValueError('Term annotation or original top-gene score differs by identifier')
    differences=[abs(ref[k][0]-actual[k][0]) for k in labels]
    report=dict(mode=mode,complete_unique_terms=len(labels),all_term_annotations_and_top_gene_values_equal=True,
        original_sha256=h1,packaged_sha256=h2,identical_printed_p=sum(d==0 for d in differences),
        median_absolute_printed_p_difference=median(differences),maximum_absolute_printed_p_difference=max(differences),
        identical_fdr_bands=sum(ref[k][1]==actual[k][1] for k in labels),
        original_fdr_bands=dict(Counter(v[1] for v in ref.values())),packaged_fdr_bands=dict(Counter(v[1] for v in actual.values())),
        random_source='Original Java Math.random without exposed seed. P/FDR differences are reported descriptively.',
        paper_cohort_or_historical_fit=False)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('release',type=Path)
    p.add_argument('mode',choices=['tissues','gene-sets'])
    p.add_argument('original',type=Path)
    p.add_argument('packaged',type=Path)
    p.add_argument('new_report',type=Path)
    args=p.parse_args()
    record=compare(args.release,args.mode,args.original,args.packaged)
    with args.new_report.open('x',encoding='utf8') as stream:
        json.dump(record,stream,indent=2)
        stream.write('\n')
    print(json.dumps(record))
