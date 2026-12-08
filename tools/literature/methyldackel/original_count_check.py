"""Recount cytosine observations independently using SAM CIGAR coordinates on the single-end human panel."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

root=Path(sys.argv[1]).resolve()
reference=''.join(s.strip() for s in open(root/'human/chr1.fa') if not s.startswith('>')).upper()
observed={name:defaultdict(Counter) for name in ('CpG','CHG','CHH')}
reads=Counter()
sam=subprocess.Popen(['samtools','view',str(root/'human/chr1.bam')],stdout=subprocess.PIPE,text=True)
for row in csv.reader(sam.stdout,delimiter='\t'):
    reads['input_records']+=1
    flag=int(row[1])
    assert not flag&1 and not any(x.startswith('XG:') for x in row[11:])
    if flag&0xf04 or int(row[4])<10:continue
    reads['eligible_records']+=1
    reverse=bool(flag&16);offset=int(row[3])-1;qpos=0;seq=row[9];qual=row[10]
    for length,op in re.findall(r'(\d+)([MIDNSHP=X])',row[5]):
        n=int(length)
        if op in 'M=X':
            for i in range(n):
                r=offset+i;q=qpos+i
                if ord(qual[q])-33<5:continue
                if reverse:
                    if reference[r]!='G' or seq[q] not in 'AG':continue
                    context='CpG' if r>0 and reference[r-1]=='C' else 'CHG' if r>1 and reference[r-2]=='C' else 'CHH'
                    methyl=seq[q]=='G'
                else:
                    if reference[r]!='C' or seq[q] not in 'CT':continue
                    context='CpG' if reference[r+1:r+2]=='G' else 'CHG' if reference[r+2:r+3]=='G' else 'CHH'
                    methyl=seq[q]=='C'
                observed[context][r][methyl]+=1
        if op in 'MDN=X':offset+=n
        if op in 'MIS=X':qpos+=n
    assert qpos==len(seq)
assert sam.wait()==0
report={}
for context,sites in observed.items():
    with (root/f'direct/chr1-all/calls_{context}.bedGraph').open() as f:
        published={int(r[1]):(int(r[4]),int(r[5])) for r in csv.reader(f,delimiter='\t') if not r[0].startswith('track ')}
    counted={r:(v[True],v[False]) for r,v in sites.items()}
    if published!=counted:
        matches=sum(published.get(k)==v for k,v in counted.items())
        raise AssertionError(f"{context}: original={len(published)}, independent={len(counted)}, matched={matches}")
    report[context]=dict(positions=len(sites),methylated=sum(v[0] for v in counted.values()),unmethylated=sum(v[1] for v in counted.values()))
out=dict(status='PASS',origin='GM12878 chr1, ENCODE ENCFF205TUV derived BWA-meth 0.2.2 alignments',
      scope='Directional single-end reads, CIGAR-aware per-base counting on GRCh38 with MAPQ >=10, base quality >=5 and masked flags 0xF04. Compared complete positions and integer M/U counts.',
      records=dict(reads),counts=report)
(root/'ORIGINAL-INDEPENDENT.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['records'],report)
