"""Extract complete paired reads from a prespecified chromosome-18 window in the submitted P056 alignment."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

REGION = "18:34000000-36000000"
TRANS = bytes.maketrans(b'ACGTRYMKBDHVNacgtrymkbdhvn',b'TGCAYRKMVHDBNtgcayrkmvhdbn')


def sha(path):
    with path.open('rb') as handle:return hashlib.file_digest(handle,'sha256').hexdigest()


def prepare(bam, out):
    out.mkdir()
    head=subprocess.check_output(['samtools','view','--no-PG','-H',str(bam)])
    groups={}; n=0; skipped=Counter()
    command=['samtools','view','--no-PG',str(bam),REGION]
    with subprocess.Popen(command,stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            n+=1
            v=line.rstrip(b'\n').split(b'\t');flag=int(v[1])
            if flag & (4|8|256|2048) or not flag&1:
                skipped['unpaired_unmapped_secondary_or_supplementary']+=1
                continue
            pair=groups.setdefault(v[0],[])
            pair.append(v)
        if proc.wait():raise RuntimeError(command)
    files={key:(out/name).open('wb') for key,name in [('archive','archive.name.sam'),('input','aligned.name.sam'),('raw','raw.name.sam'),('r1','reads_1.fastq'),('r2','reads_2.fastq')]}
    for key in ['archive','input','raw']:
        for line in head.splitlines():
            if line.startswith(b'@HD'):
                fields=[f for f in line.split(b'\t') if not f.startswith((b'SO:',b'SS:'))]
                line=b'\t'.join(fields+[b'SO:unsorted'])
            files[key].write(line+b'\n')
    tags=Counter();marks=Counter();sizes=Counter();pair_dups=Counter()
    for name,pair in sorted(groups.items()):
        pair.sort(key=lambda v:(int(v[1])>>7)&1)
        if len(pair)!=2 or [int(v[1])&192 for v in pair]!=[64,128]:
            skipped['records_without_one_complete_primary_pair']+=len(pair)
            continue
        duplicate=[bool(int(v[1])&1024) for v in pair];pair_dups[str(sum(duplicate))]+=1
        for mate,v in enumerate(pair,1):
            flag=int(v[1]);files['archive'].write(b'\t'.join(v)+b'\n')
            alignment=list(v);alignment[1]=str(flag&~1024).encode()
            files['input'].write(b'\t'.join(alignment)+b'\n')
            seq,qual=v[9],v[10]
            if flag&16:seq,qual=seq.translate(TRANS)[::-1],qual[::-1]
            assert seq!=b'*' and len(seq)==len(qual)
            rg=[a for a in v[11:] if a.startswith(b'RG:Z:')]
            assert len(rg)==1
            raw=[name,b'77' if mate==1 else b'141',b'*',b'0',b'0',b'*',b'*',b'0',b'0',seq,qual,*rg]
            files['raw'].write(b'\t'.join(raw)+b'\n')
            files['r'+str(mate)].write(b'@'+name+b'\n'+seq+b'\n+\n'+qual+b'\n')
            sizes[str(len(seq))]+=1
            for a in v[11:]:tags[a[:2].decode()]+=1
            marks['soft_clipped_records']+=int(b'S' in v[5]); marks['duplicate_records']+=int(bool(flag&1024))
    for f in files.values():f.close()
    for name in ['archive.name','aligned.name','raw.name']:
        sam=out/(name+'.sam');dest=out/(name+'.bam');subprocess.run(['samtools','view','--no-PG','-bh','-o',str(dest),str(sam)],check=True)
        sam.unlink()
    metadata=dict(status='PASS',run='ERR3524874',region=REGION,window_alignment_records=n,
                  filter_counts=dict(skipped),intact_pairs=sum(pair_dups.values()),paired_duplicate_flag_counts=dict(pair_dups),
                  deposited_alignment_counts=dict(marks),deposited_auxiliary_tag_counts=dict(sorted(tags.items())),
                  instrument_orientation_read_lengths=dict(sizes),files={p.name:dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(out.iterdir())},
                  scope='Both primary mapped mates present in the specified deposited alignment window. Input order is lexical by original read name, then first/second mate. Only duplicate flags were cleared in the aligned re-marking input. Unaligned replay uses forward instrument orientation, original quality scores and read groups reconstructed from the submitted alignment.')
    (out/'panel.json').write_text(json.dumps(metadata,indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('coordinate_bam',type=Path);parser.add_argument('out',type=Path)
    args=parser.parse_args();prepare(args.coordinate_bam,args.out)
