# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise the contiguous grouped workflow with 1,000,000 tests on a 64 MiB Java heap."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check(args):
    d = args.out
    d.mkdir(parents=True,exist_ok=False)
    data, results = d/'cohorts.tsv.gz', d/'results'
    # Exactly one small P per family, plus ties, with variable fitted pi0 at lambda 0.5.
    with gzip.open(data,'wt',encoding='ascii',newline='') as stream:
        stream.write('cohort\tchromosome\tp\n')
        for g in range(1000):
            high = 225 + g % 250
            key = f'C{g//20}\t{g%20+1}\t'
            stream.write(key+'0.00001\n'+(key+'0.25\n')*(999-high)+(key+'0.5\n')*high)
    subprocess.run([args.java,'-Xmx64m','-jar',args.jar,'qvalue','grouped','--input',data,
                    '--group-columns','cohort,chromosome','--lambda','.5','--lfdr-out','false',
                    '--comparison','lt','--fdr-level','.05','--contiguous','true','--out',results],
                   check=True,timeout=240)
    with (results/'families.tsv').open() as f:
        groups = list(csv.DictReader(f,delimiter='\t'))
    require(len(groups)==1000, 'Group count')
    for g,row in enumerate(groups):
        pi = (225+g%250)/500
        require((row['cohort'],row['chromosome'])==(f'C{g//20}',str(g%20+1)) and
                row['n']=='1000' and row['status']=='OK' and row['discoveries']=='1' and
                float(row['pi0'])==pi and float(row['largest_passing_p'])==.00001, f'Group {g}')
    max_error = 0
    with (results/'rows.tsv').open() as f:
        reader = csv.reader(f,delimiter='\t')
        require(next(reader)==['row','id','family','p','qvalue','lfdr','significant'], 'Header')
        n = 0
        for n,row in enumerate(reader,1):
            g,i = divmod(n-1,1000)
            high = 225+g%250
            pi = high/500
            # Ties use the final rank. At most 474 of 1,000 values are 0.5.
            p,q = ((.00001,.01*pi) if i==0 else
                   (.25,pi*250/(1000-high)) if i<1000-high else (.5,pi*.5))
            error = abs(float(row[4])-q)
            require(row[:3]==[str(n),str(n),str(g+1)] and float(row[3])==p and
                    row[5:]==['NA','TRUE' if i==0 else 'FALSE'] and
                    math.isfinite(error) and error < 1e-14, f'Unexpected result at {n}')
            max_error = max(max_error,error)
        require(n==1000000,'Test count')
    record = dict(families=len(groups),heap_mib=64,checked_rows=n,selected=1000,
                  maximum_absolute_q_error=max_error,synthetic=True)
    (d/'stress.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')
    print(record)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--java',default='java')
    p.add_argument('--jar',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    check(p.parse_args())
