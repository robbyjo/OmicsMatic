"""Prepare two chromosome-specific source HPRep fits from released P046 4DN pairs."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import struct
import subprocess
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pyBigWig


def sha(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def source_rows(path, region):
    offset = 0
    pending = b''
    lo, hi = region['begin_virtual'], region['end_virtual']
    with path.open('rb') as data:
        while header := data.read(18):
            size = struct.unpack_from('<H', header, 16)[0] + 1
            block = zlib.decompress(header + data.read(size - 18), wbits=31)
            left = lo & 65535 if offset == 0 else 0
            right = hi & 65535 if region['begin_byte'] + offset == hi >> 16 else len(block)
            lines = (pending + block[left:right]).split(b'\n')
            pending = lines.pop()
            yield from lines
            offset += size
    if pending:
        raise ValueError('Incomplete final pairs record')
    if offset != region['bytes']:
        raise ValueError('Incomplete paired-contact range')


def resources(stage):
    inputs = stage / 'reference-inputs'
    ranges = json.loads((stage / 'ranges.json').read_bytes())
    info = {sample['accession']: sample for sample in ranges}
    sheet = []
    for filename in sorted(stage.glob('4DNES*.json')):
        meta = json.loads(filename.read_bytes())
        alias = meta['aliases'][0].split(':')[1]
        sample = alias.split('-')[0]
        lineage = alias.rsplit('-', 1)[1]
        pair = next(f for f in meta['processed_files'] if f['file_type_detailed'] == 'contact list-combined (pairs)')
        assert len(meta['replicate_exps']) == 1
        sheet.append(dict(sample=sample, lineage=lineage, assay_alias=alias, set=meta['accession'], experiment=meta['replicate_exps'][0]['replicate_exp']['accession'], pairs=pair['accession'], all_index_lines=info[pair['accession']]['parts']['chr1']['source_index_lines']))
    assert len(sheet) == 12 and len({row['sample'] for row in sheet}) == 12
    (stage / 'samples.json').write_text(json.dumps(sorted(sheet, key=lambda r:r['sample']),indent=2)+'\n')
    with pyBigWig.open(str(inputs / 'P046-anchors.bb')) as bb:
        for chrom in ('chr1','chr21'):
            folder = inputs / chrom
            folder.mkdir(exist_ok=True)
            intervals = [(a,b) for a,b,*rest in bb.entries(chrom,0,bb.chroms()[chrom])]
            bins = sorted({i for a,b in intervals for i in range(a//5000,b//5000+1)})
            for reference_name,label in [('true','physical'),('alias','source')]:
                outchrom = chrom if reference_name=='true' else 'chr1'
                with (folder/(label+'-peaks.bed')).open('w') as out:
                    for a,b in intervals: out.write(f'{outchrom}\t{a}\t{b}\n')
                with (folder/(label+'-anchor-bins.tsv')).open('w') as out:
                    for i in bins: out.write(f'{outchrom}\t{i*5000}\t{(i+1)*5000}\n')
            with (inputs / 'hg38_F_GC_M_arima_5Kb_el.txt').open() as src, (folder / 'source-features.tsv').open('w') as out:
                for line in src:
                    fields = line.rstrip('\n').split('\t')
                    if fields[0] == chrom:
                        fields[0]='chr1'
                        out.write('\t'.join(fields)+'\n')
            summary=dict(physical_chromosome=chrom,source_chromosome='chr1',peaks=len(intervals),inclusive_stage3_anchor_bins=len(bins),physical_anchor_sha256=sha(folder/'physical-anchor-bins.tsv'),source_anchor_sha256=sha(folder/'source-anchor-bins.tsv'),features_sha256=sha(folder/'source-features.tsv'))
            (folder/'resources.json').write_text(json.dumps(summary,indent=2)+'\n')
    return sheet,info


def run(task):
    stage, splitter, row, chromosome, data = task
    sample=row['sample']; reference=stage/'reference-inputs'/chromosome
    work=stage/'prepared'/chromosome/sample
    result=work/'READY.json'
    if result.exists():
        return json.loads(result.read_bytes())
    work.mkdir(parents=True,exist_ok=True);coords=work/'contacts';coords.mkdir(exist_ok=True)
    inputs=stage/'ranges'/row['pairs'];source=inputs/data['filename']
    if sha(source)!=data['sha256']:
        raise ValueError('Source range changed for '+sample)
    counts={'short':0,'long_eligible_for_distance_filter':0,'long_beyond_max_bin_separation':0,'all_chromosome_pairs':0}
    bchrom=chromosome.encode()
    with (coords/'chr1.short.bed').open('wb') as short,(coords/'chr1.long.bedpe').open('wb') as long:
        for line in source_rows(source,data):
            fields=line.split(b'\t');assert fields[1]==fields[3]==bchrom and len(fields)>=7
            a,b=sorted((int(fields[2])-1,int(fields[4])-1))
            counts['all_chromosome_pairs']+=1
            if b-a < 1000:
                short.write(f'chr1\t{a}\t{b+1}\tcontact\n'.encode());counts['short']+=1
            elif b//5000 - a//5000 <= 200:
                long.write(f'chr1\t{a}\t{a+1}\tchr1\t{b}\t{b+1}\n'.encode());counts['long_eligible_for_distance_filter']+=1
            else:
                counts['long_beyond_max_bin_separation']+=1
    settings=dict(OUT_DIR=str(work)+'/',BINNING_RANGE=1000000,BIN_SIZE=5000,DATASET_NAME=sample,MACS2_PATH=reference/'source-peaks.bed',GF_PATH=reference/'source-features.tsv',LONG_PATH=str(coords)+'/',LONG_FORMAT='[CHROMOSOME].long.bedpe',SHORT_PATH=str(coords)+'/',SHORT_FORMAT='[CHROMOSOME].short.bed',N_CHROMS=1,SEX_CHROMS='None')
    config=work/'source.config'
    config.write_text(''.join(f'{k}={v}\n' for k,v in settings.items()))
    with (work/'source.log').open('w') as log:
        subprocess.run([sys.executable, str(splitter), str(config)],stdout=log,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
    tables={}
    for kind in ['and','xor']:
        name=f'reg_raw.chr1.{sample}.5k.{kind}';table=work/name
        with table.open() as src:
            header=src.readline().rstrip().split('\t');assert set(['bin1_mid','bin2_mid','dist','count','logl','loggc','logm','logShortCount'])<=set(header)
            rows=sum(1 for _ in src)
        tables[kind]=dict(filename=name,rows=rows,sha256=sha(table))
    doc=dict(sample=sample,physical_chromosome=chromosome,source_chromosome='chr1',input_counts=counts,tables=tables,source_splitter_sha256=sha(splitter))
    result.write_text(json.dumps(doc,indent=2)+'\n');print(sample,chromosome,counts['all_chromosome_pairs'],flush=True)
    return doc

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study',required=True,type=Path)
    parser.add_argument('--splitter',required=True,type=Path)
    parser.add_argument('--workers',type=int,default=3)
    args=parser.parse_args()
    args.study=args.study.resolve()
    args.splitter=args.splitter.resolve()
    sheet,info=resources(args.study)
    ordered=sorted(sheet,key=lambda r:(r['lineage']!='oRG',r['sample']))
    tasks=[(args.study,args.splitter,s,c,info[s['pairs']]['parts'][c]) for c in ('chr1','chr21') for s in ordered]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        summaries=list(pool.map(run,tasks))
    (args.study/'prepared.json').write_text(json.dumps(summaries,indent=2)+'\n')

if __name__=='__main__': main()
