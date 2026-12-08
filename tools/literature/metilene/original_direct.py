"""Run the authors' metilene 0.2-8 on measured, public colon WGBS."""
import collections
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

PROFILES={
 'discover-default':('complete',1,[]),
 'discover-bh':('complete',1,['-c','2','-m','5','-d','0.15','-M','500','-G','1000','-v','0.6']),
 'regions-default':('complete',2,[]),
 'regions-bh':('small',2,['-c','2','-d','0']),
 'cpg-default':('complete',3,[]),
 'cpg-bh':('small',3,['-c','2','-d','0']),
 'missing-discover':('missing',1,['-X','2','-Y','2','-s','42','-m','5']),
 'missing-regions':('missing',2,['-X','2','-Y','2','-s','42']),
 'missing-cpg':('missing',3,['-X','2','-Y','2','-s','42']),
 'missing-cpg-strict':('missing',3,['-X','3','-Y','3','-s','42']),
 'reversed-regions':('small',2,['-c','2','-d','0']),
 'discover-threads':('complete',1,['-t','2'])
}
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def run(exe,root,case,panel,mode,extra,dest):
    a,b=('normal','tumor') if case=='reversed-regions' else ('tumor','normal')
    args=[str(exe),'-a',a,'-b',b,'-f',str(mode),*extra]
    if mode==2:args+=['-B',str(root/f'human/{panel}.bed')]
    args.append(str(root/f'human/{panel}.tsv'))
    dest.mkdir(parents=True,exist_ok=True);raw=dest/(case+'.tsv');log=dest/(case+'.log')
    with raw.open('w') as out,log.open('w') as err:
        subprocess.run(args,stdout=out,stderr=err,check=True,timeout=1800)
    tests=int(re.findall(r'Number of Tests:\s*(\d+)',log.read_text())[-1])
    with raw.open() as f:rows=list(csv.reader(f,delimiter='\t'))
    assert all(len(x)==10 for x in rows)
    return dict(rows=len(rows),tests=tests,sha256=sha(raw),
       nonfinite_pvalue_rows=sum(any(s.lower() in ('nan','-nan','inf','-inf') for s in [x[3],x[6],x[7]]) for x in rows),
       q_below_0_05=sum(float(x[3])<.05 for x in rows),q_below_0_01=sum(float(x[3])<.01 for x in rows))
def main():
    root=Path(sys.argv[1]).resolve();prefix=Path(sys.argv[2]).resolve()
    original=prefix/'bin/metilene';other=prefix/'bin/metilene-bioconda'
    assert sha(original)=='41d56a10b8c6330df1cf56ad19a9e8e70be98d5b70c7305a6a504fc21892c026'
    result={};comparison={}
    for case,(panel,mode,extra) in PROFILES.items():
        result[case]=run(original,root,case,panel,mode,extra,root/'direct')
        if case in ('discover-default','regions-default','cpg-default','missing-cpg'):
            check=run(other,root,case,panel,mode,extra,root/'bioconda')
            first=(root/'direct'/(case+'.tsv')).read_text().splitlines()
            second=(root/'bioconda'/(case+'.tsv')).read_text().splitlines()
            comparison[case]={'bioconda_rows':check['rows'],'exact_row_multiset':collections.Counter(first)==collections.Counter(second),'exact_file':check['sha256']==result[case]['sha256']}
    report=dict(status='PASS',original='Authors’ Linux x86-64 ELF 0.2-8',source_profiles=result,independent_bioconda_comparison=comparison)
    (root/'ORIGINAL-DIRECT.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    print('source profiles',len(result))
if __name__=='__main__':main()
