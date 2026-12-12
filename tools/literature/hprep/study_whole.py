"""Balance complete autosomal P046 contact lists and prepare the original source regressor inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import pyBigWig

def sha(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source,'sha256').hexdigest()

def read_counts(path):
    with path.open() as source:
        return [{key:(value if key=='chrom' else int(value)) for key,value in row.items()} for row in csv.DictReader(source,delimiter='\t')]

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--stage',required=True,type=Path)
    cli.add_argument('--workers',type=int,default=4)
    cli.add_argument('--stage1',action='store_true')
    cli.add_argument('--splitter',required=True,type=Path)
    cfg=cli.parse_args()
    root=cfg.stage.resolve();cfg.splitter=cfg.splitter.resolve();output=root/'full-depth';output.mkdir(exist_ok=True)
    chroms=['chr'+str(i) for i in range(1,23)]
    samples=json.loads((root/'samples.json').read_bytes())
    subsets={r['accession']:r['parts'] for r in json.loads((root/'ranges.json').read_bytes())}
    full_peaks=output/'study-autosomal-peaks.bed';full_anchors=output/'study-autosomal-stage3-anchors.tsv'
    with pyBigWig.open(str(root/'reference-inputs/P046-anchors.bb')) as f,full_peaks.open('w') as peaks,full_anchors.open('w') as anchors:
        for chrom in chroms:
            rows=f.entries(chrom,0,f.chroms()[chrom]); sites=set()
            for start,end,*_ in rows:
                peaks.write(f'{chrom}\t{start}\t{end}\n');sites.update(range(start//5000,end//5000+1))
            for i in sorted(sites):anchors.write(f'{chrom}\t{i*5000}\t{(i+1)*5000}\n')

    def prepare_library(sample):
        name=sample['sample'];acc=sample['pairs'];sample_dir=output/name;sample_dir.mkdir(exist_ok=True)
        roster=sample_dir/'ranges.tsv'
        lines=[]
        for chrom in chroms:
            if chrom in ('chr1','chr21'):
                record=subsets[acc][chrom];src=root/'ranges'/acc/record['filename']
            else:
                folder=root/'autosome-ranges'/acc;manifest=folder/(chrom+'.json')
                for _ in range(1500):
                    if manifest.exists():break
                    time.sleep(2)
                record=json.loads(manifest.read_bytes());src=folder/record['filename']
            assert src.stat().st_size==record['bytes'] and sha(src)==record['sha256']
            lines.append(f"{chrom}\t{src.relative_to(root).as_posix()}\t{record['begin_virtual']}\t{record['end_virtual']}\n")
        roster.write_text(''.join(lines))
        counts=sample_dir/'all-counts.tsv'
        subprocess.run([str(root/'study_depth'),'count',str(roster),str(full_peaks),str(sample_dir),'0','0','0',name,str(counts)],cwd=root,check=True)
        tally=read_counts(counts)
        assert [r['chrom'] for r in tally]==chroms
        for item in tally:
            if item['chrom'] in ('chr1','chr21'):
                previous=root/'prepared'/item['chrom']/name/'READY.json'
                if previous.exists():
                    pc=json.loads(previous.read_bytes())['input_counts']
                    assert pc['all_chromosome_pairs']==item['all'] and pc['short']==item['short_lt1000']
        print('counted',name,sum(x['eligible_2kb_and_xor'] for x in tally),flush=True)
        return dict(sample=name,tally=tally,eligible=sum(x['eligible_2kb_and_xor'] for x in tally),physical_pairs=sum(x['all'] for x in tally))
    with ThreadPoolExecutor(max_workers=cfg.workers) as pool:counted=list(pool.map(prepare_library,samples))
    target=min(10000000,min(row['eligible'] for row in counted))
    assert target>0
    (output/'denominators.json').write_text(json.dumps(dict(common_target=target,samples=counted),indent=2)+'\n')
    def choose(row):
        name=row['sample'];sample_dir=output/name;contacts=sample_dir/'contacts';contacts.mkdir(exist_ok=True)
        seed=20261212+int(name.removeprefix('IJ'))
        selected=sample_dir/'selected-counts.tsv'
        subprocess.run([str(root/'study_depth'),'sample',str(sample_dir/'ranges.tsv'),str(full_peaks),str(contacts),str(seed),str(row['eligible']),str(target),name,str(selected)],cwd=root,check=True)
        tally=read_counts(selected);assert sum(r['selected_eligible'] for r in tally)==target
        for one,two in zip(row['tally'],tally,strict=True):
            assert all(one[key]==two[key] for key in ('chrom','all','short_lt1000','eligible_2kb_and_xor'))
        manifest=dict(sample=name,seed=seed,target=target,eligible=row['eligible'],sampling_fraction=target/row['eligible'],inputs=[dict(file=p.name,sha256=sha(p),bytes=p.stat().st_size) for p in sorted(contacts.iterdir())],per_chromosome=tally)
        (sample_dir/'selection.json').write_text(json.dumps(manifest,indent=2)+'\n')
        if cfg.stage1:
            raw=sample_dir/'raw';raw.mkdir(exist_ok=True)
            params=dict(OUT_DIR=str(raw)+'/',BINNING_RANGE=1000000,BIN_SIZE=5000,DATASET_NAME=name,MACS2_PATH=full_peaks,GF_PATH=root/'reference-inputs/hg38_F_GC_M_arima_5Kb_el.txt',LONG_PATH=str(contacts)+'/',LONG_FORMAT='[DATASET_NAME].[CHROMOSOME].long.bedpe',SHORT_PATH=str(contacts)+'/',SHORT_FORMAT='[DATASET_NAME].[CHROMOSOME].short.bed',N_CHROMS=22,SEX_CHROMS='None')
            config=sample_dir/'source.config';config.write_text(''.join(f'{k}={v}\n' for k,v in params.items()))
            with (sample_dir/'source-stage1.log').open('w') as log:
                subprocess.run([sys.executable,str(cfg.splitter),str(config)],stdout=log,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
            tables={}
            for chrom in chroms:
                for kind in ['and','xor']:
                    path=raw/f'reg_raw.{chrom}.{name}.5k.{kind}'
                    with path.open() as f:
                        header=f.readline().rstrip().split('\t');assert set(['bin1_mid','bin2_mid','dist','count','logl','loggc','logm','logShortCount'])<=set(header)
                        tables[path.name]={'rows':sum(1 for _ in f),'sha256':sha(path)}
            manifest['raw_tables']=tables
        (sample_dir/'READY.json').write_text(json.dumps(manifest,indent=2)+'\n')
        print('prepared',name,target,flush=True)
        return dict(sample=name,eligible=row['eligible'],selected_usable=target,seed=seed,selection_sha256=sha(sample_dir/'READY.json'),source_tables=len(manifest.get('raw_tables',{})),raw_table_rows=sum(v['rows'] for v in manifest.get('raw_tables',{}).values()))
    with ThreadPoolExecutor(max_workers=cfg.workers) as pool:final=list(pool.map(choose,counted))
    (output/'cohort.json').write_text(json.dumps(dict(target=target,cases=final,splitter_sha256=sha(cfg.splitter),peaks_sha256=sha(full_peaks),stage3_anchor_sha256=sha(full_anchors)),indent=2)+'\n')

if __name__=='__main__':main()
