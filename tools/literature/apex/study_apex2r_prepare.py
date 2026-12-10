"""Generate original Apex2R inputs from the public GEUVADIS APEX benchmark."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path


def write(path,header,data):
    with path.open('x',newline='',encoding='utf-8') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(data)


def main(base,out):
    base=base.resolve()
    with (base/'step/meta.cis_meta.stepwise.tsv').open() as f:
        selected=defaultdict(list)
        for r in csv.DictReader(f,delimiter='\t'):
            selected[r['#gene']].append(r['variant'])
    groups={g:vs for g,vs in selected.items() if len(vs)>1}
    if sorted(map(len,groups.values()))!=[2,2,4]:raise ValueError('Unexpected signal counts for the public benchmark')
    for s in ('A','B'):
        for suffix in ('vcov.bin','vcov.idx.gz','cis_gene_table.txt.gz','cis_sumstats.txt.gz'):
            if not (base/s/('cohort.'+suffix)).is_file():raise FileNotFoundError(base/s/('cohort.'+suffix))
    out.mkdir()
    write(out/'studies.tsv',['study','prefix'],[(s,base/s/'cohort') for s in ('A','B')])
    write(out/'signals.tsv',['gene','variant'],[(g,v) for g,vs in groups.items() for v in vs])
    write(out/'genes.tsv',['gene'],[(g,) for g in sorted(groups)])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('original_2021_runs',type=Path);p.add_argument('new_output',type=Path)
    a=p.parse_args();main(a.original_2021_runs,a.new_output)
