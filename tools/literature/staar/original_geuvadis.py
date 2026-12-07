"""Prepare the published CEU GEUVADIS experiment without using association results for feature selection."""
import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

def write(path, header, rows):
    with path.open("w", newline="") as fh:
        writer=csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)

def prepare(root):
    source=root/"src/geuvadis/GeuvadisTranscriptExpr/inst/extdata"
    with (source/"TrQuantCount_CEU_chr19.tsv").open() as fh:
        rows=csv.reader(fh,delimiter="\t")
        ids=next(rows)[2:]
        by_gene=defaultdict(list)
        total=[0.0]*len(ids)
        for transcript,gene,*records in rows:
            x=[float(v) for v in records]
            by_gene[gene].append((transcript,x))
            total=[a+b for a,b in zip(total,x)]
    with (source/"genes_chr19.bed").open() as fh:
        bounds=sorted((int(a),int(b),g) for _,a,b,g in csv.reader(fh,delimiter="\t") if g in by_gene)
    with (source/"genotypes_CEU_chr19.tsv").open() as fh:
        rows=csv.reader(fh,delimiter="\t")
        if next(rows)[4:]!=ids:raise ValueError("Measured sample orders disagree")
        variants=[]
        for chrom,start,end,snp,*g in rows:
            if "-1" in g:continue
            g=bytes(map(int,g))
            if len(g)!=len(ids) or max(g)>2:raise ValueError("Invalid complete diploid call")
            mac=min(sum(g),2*len(g)-sum(g))
            if 0 < mac/(2*len(g)) < 0.12:
                variants.append((int(start),snp,g,mac))
    for start,end,gene in bounds:
        panel=[v for v in variants if start < v[0] <= end]
        small=sum(v[3]/(2*len(ids))<.05 for v in panel)
        if not (16<=small and len(panel)<=220 and any(v[3]>10 for v in panel)):continue
        trs=sorted(by_gene[gene])
        summed=[sum(x) for x in zip(*(t[1] for t in trs))]
        binary=[(t,[int(a>1) for a in x]) for t,x in trs if 20<=sum(a>1 for a in x)<=len(ids)-20]
        if not binary or sum(x>1 for x in summed)<len(ids)*.8:continue
        transcript,detected=binary[0]
        break
    else:raise ValueError("No prespecified measured panel")
    out=root/"inputs/geuvadis";out.mkdir(exist_ok=True,parents=True)
    vars=[v[1] for v in panel]
    write(out/"genotypes.tsv",["sample_id",*vars],([id0,*[v[2][i] for v in panel]] for i,id0 in enumerate(ids)))
    write(out/"samples.tsv",["sample_id","expression","detected","log_library"],
          ((id0,math.log1p(x),d,math.log(t)) for id0,x,d,t in zip(ids,summed,detected,total)))
    midpoint=(start+end)/2
    distances=[abs(v[0]-midpoint) for v in panel]
    ranks=sorted(set(distances))
    # PHRED of positional centrality percentile. The minimum distance receives the highest weight.
    scores=[-10*math.log10((1+ranks.index(d))/(1+len(ranks))) for d in distances]
    write(out/"annotations.tsv",["variant_id","centrality"],zip(vars,scores))
    sets=[(gene,"gene_span",v[1]) for v in panel]
    sets.extend((gene,"left_half",v[1]) for v in panel if v[0]<=midpoint)
    sets.extend((gene,"right_half",v[1]) for v in panel if v[0]>midpoint)
    write(out/"sets.tsv",["gene","mask","variant_id"],sets)
    s=dict(dataset="GeuvadisTranscriptExpr 1.40.0, CEU chr19",samples=len(ids),gene=gene,transcript=transcript,
           interval_one_based=[start+1,end],variants=len(panel),rare_at_0_05=small,detected_above_one_count=sum(detected),
           genotype_complete=True,variant_ids_sha256=hashlib.sha256(("\n".join(vars)+"\n").encode()).hexdigest())
    (out/"summary.json").write_text(json.dumps(s,indent=2)+"\n");print(s)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True)
    prepare(p.parse_args().root.resolve())
