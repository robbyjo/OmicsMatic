"""Run the original paired trimmer on contiguous portions of a single library and verify its common settings."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

TOTAL_PAIRS=167915227
READS_PER_SHARD=10000000

def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def run(stage,trim,cut,workers):
    shards=stage/'shards';out=stage/'trim';out.mkdir(exist_ok=True)
    mate1=sorted(shards.glob('r1.*.fastq'));mate2=sorted(shards.glob('r2.*.fastq'))
    assert len(mate1)==len(mate2)==17
    def trim_one(item):
        idx,(a,b)=item
        assert a.name.replace('r1.','r2.')==b.name
        dest=out/f'{idx:02d}';dest.mkdir()
        cmd=['perl',str(trim),'--paired','--path_to_cutadapt',str(cut),'--output_dir',str(dest),str(a),str(b)]
        log=dest/'caller.log'
        with log.open('wb') as f:subprocess.run(cmd,stdout=f,stderr=f,check=True)
        reports=sorted(dest.glob('*trimming_report.txt'));assert len(reports)==2
        r1=list(dest.glob('*_val_1.fq*'));r2=list(dest.glob('*_val_2.fq*'));assert len(r1)==len(r2)==1
        report_text='\n'.join(p.read_text() for p in reports)
        return dict(chunk=idx,input_r1=a.name,input_r2=b.name,expected_input_pairs=READS_PER_SHARD if idx<16 else TOTAL_PAIRS%READS_PER_SHARD,
                    read1=str(r1[0].relative_to(stage)),read2=str(r2[0].relative_to(stage)),
                    report_sha256={p.name:digest(p) for p in reports},parameter_lines=[s.strip() for s in report_text.splitlines() if re.match(r'^(Adapter sequence:|Quality Phred score cutoff:|Length cut)',s,re.I)],
                    cutadapt_input_lines=[s.strip() for s in report_text.splitlines() if re.search(r'total reads processed|total read pairs processed',s,re.I)],
                    retained_pair_lines=[s.strip() for s in (report_text+'\n'+log.read_text()).splitlines() if re.search(r'paired-end reads analysed|sequence pairs removed|validated.*pairs|pairs passing|paired.end reads removed',s,re.I)])
    with ThreadPoolExecutor(workers) as pool:rows=list(pool.map(trim_one,enumerate(zip(mate1,mate2))))
    (stage/'trim-chunks.json').write_text(json.dumps(rows,indent=2)+'\n')
    assert all(r['parameter_lines'] and r['parameter_lines']==rows[0]['parameter_lines'] for r in rows)
    for r in rows:
        n=[int(re.search(r'processed:\s*([\d,]+)',line,re.I).group(1).replace(',','')) for line in r['cutadapt_input_lines']]
        assert len(n)==2 and n==[r['expected_input_pairs']]*2,(r['chunk'],n)
    (stage/'trim-ready').write_text('PASS\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for name in ['stage','trim-galore','cutadapt']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--workers',type=int,default=8);a=p.parse_args();run(a.stage.resolve(),a.trim_galore.resolve(),a.cutadapt.resolve(),a.workers)
