"""Audit all deposited codon coordinates/counts and restore the empirical alignment reference."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import numpy as np

FIG_IDS={"GSM8196131","GSM8196132","GSM8196133","GSM8196134"}
STOPS={b"TAA",b"TAG",b"TGA"}


def scan(job):
    path,out,make_ref=job
    acc=path.name.split("_")[0]
    keep_counts=acc in FIG_IDS
    coords=hashlib.sha256();transcripts=hashlib.sha256()
    records=Counter();core=Counter();missing=Counter();firsts=Counter();lasts=Counter()
    counts=[];genes=[];sizes=[];allcounts=0;rows=0
    fasta=(out/"reported-reference.fa").open("wb") if make_ref else None
    annot=(out/"annotation.tsv").open("w") if make_ref else None
    if annot:annot.write("transcript\tl_utr5\tl_cds\tl_utr3\n")
    with gzip.open(path,"rb") as handle:
        for tx,ls in itertools.groupby(handle,lambda line:line.partition(b"\t")[0]):
            transcript_counts=[];seq=[];first=None
            for line in ls:
                _,pos,codon,raw=line.rstrip().split(b"\t")
                p=int(float(pos));count=float(raw)
                if first is None:first=p
                assert p==first+len(seq) and count.is_integer() and count>=0 and len(codon)==3
                seq.append(codon);transcript_counts.append(int(count))
            seq=b"".join(seq);positions=len(transcript_counts);last=first+positions-1
            assert first<=0<=last
            firsts[first]+=1;lasts[last]+=1
            coords.update(tx+b"\t"+str(first).encode()+b"\t"+seq+b"\n")
            transcripts.update(tx+b"\n"); rows+=positions
            txsum=sum(transcript_counts);allcounts+=txsum
            genes.append(txsum);sizes.append(positions)
            if keep_counts: counts.append(np.asarray(transcript_counts,dtype=np.uint32))
            # Where all 7 downstream triplets are present, the last CDS codon is at last-7.
            start=-3*first;end=3*(positions-7);stop=seq[end-3:end]
            ok=first==-7 and end>start and stop in STOPS
            records["seven_triplets_on_each_side_and_terminal_stop"]+=int(ok)
            if not ok: missing["no_expected_terminal_stop_or_flank"]+=1
            if seq[start:start+3]==b"ATG":records["AUG_at_zero"]+=1
            if fasta:
                fasta.write(b">"+tx+b"\n"+seq+b"\n")
                if ok:annot.write(f"{tx.decode()}\t{start}\t{end-start}\t{len(seq)-end}\n")
            core["reads_from_complete_reference"]+=txsum if ok else 0
    if fasta:fasta.close();annot.close()
    if keep_counts:
        np.save(out/(acc+".codon-counts.npy"),np.concatenate(counts))
        np.save(out/(acc+".tx-counts.npy"),np.asarray(genes,dtype=np.uint64))
        np.save(out/(acc+".tx-lengths.npy"),np.asarray(sizes,dtype=np.uint32))
    return dict(accession=acc,transcripts=len(genes),codon_rows=rows,read_counts=allcounts,
                coordinate_sequence_sha256=coords.hexdigest(),transcript_order_sha256=transcripts.hexdigest(),
                start_position_counts=dict(firsts),annotation_checks=dict(records),unassigned_annotation=dict(missing))


def main(stage):
    out=stage/"analysis";files=sorted((stage/"refs").glob("GSM*codon.txt.gz"));assert len(files)==12
    with ProcessPoolExecutor(4) as ex: checks=list(ex.map(scan,[(p,out,i==0) for i,p in enumerate(files)]))
    groups=Counter(r["coordinate_sequence_sha256"] for r in checks)
    outrec=dict(status="PASS",input_tables=len(files),distinct_coordinate_signatures=len(groups),
                samples=checks,reference_source=files[0].name,
                annotation_convention="The transcript sequence follows consecutive deposited codons. Primary CDS annotation requires seven upstream triplets and an in-frame stop seven triplets before the end. Unresolved boundaries are excluded from footprint fitting, with alignments still competing against all released transcripts.")
    pairs=[]
    for a,b in (("GSM8196131","GSM8196132"),("GSM8196133","GSM8196134")):
        ar=next(r for r in checks if r["accession"]==a);br=next(r for r in checks if r["accession"]==b)
        assert ar["coordinate_sequence_sha256"]==br["coordinate_sequence_sha256"]
        for unit in ("tx","codon"):
            x=np.load(out/(a+"."+unit+"-counts.npy"));y=np.load(out/(b+"."+unit+"-counts.npy"))
            pos=(x>0)&(y>0)
            pairs.append(dict(samples=[a,b],unit=unit,rows=len(x),positive_in_both=int(pos.sum()),
                pearson_raw_all=float(np.corrcoef(x,y)[0,1]),pearson_raw_shared_positive=float(np.corrcoef(x[pos],y[pos])[0,1]),
                pearson_log10_shared_positive=float(np.corrcoef(np.log10(x[pos]),np.log10(y[pos]))[0,1]),
                pearson_log1p_all=float(np.corrcoef(np.log1p(x.astype(float)),np.log1p(y.astype(float)))[0,1])))
    outrec["replicate_comparisons"]=pairs
    (stage/"STUDY-CODONS.json").write_text(json.dumps(outrec,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);main(p.parse_args().stage)
