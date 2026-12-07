"""Stream five published K562 annotation fields and prepare the P153 historical eQTL overlap inputs."""
import argparse
from collections import defaultdict
from bisect import bisect_right
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
from urllib.request import urlopen

URL="https://data.broadinstitute.org/scE2Gpredictions/K562_Xu/scE2G/pairs.E2G.scE2G_multiome.res.tsv.gz"
SCORE="E2G.Score.qnorm"
CUTOFF=0.177
BINS=(10,100,250,1000,30000)


class HashedReader(io.RawIOBase):
    def __init__(self,source):
        self.source=source;self.digest=hashlib.sha256();self.bytes=0
    def readable(self):return True
    def readinto(self,buffer):
        data=self.source.read(len(buffer));self.digest.update(data);self.bytes+=len(data);buffer[:len(data)]=data;return len(data)


def main(a):
    a.out.mkdir(parents=True,exist_ok=True)
    ref=a.source/"resources/genome_annotation"
    def tss(file):
        genes=defaultdict(list)
        for row in csv.reader((ref/file).open(),delimiter="\t"):
            genes[row[3]].append((int(row[1])+int(row[2]))/2)
        return {g:sum(x)/len(x) for g,x in genes.items()}
    tss_ref=tss("CollapsedGeneBounds.hg38.intGENCODEv43.TSS500bp.bed6")
    method_genes=tss("CollapsedGeneBounds.hg38.bed")
    if a.predictions:
        prof={"submitted":0,"eligible_threshold_and_universe":0,"missing_or_nonfinite_score":0}
        first_by_peak={};high_peaks=set()
        with urlopen(URL,timeout=120) as response:
            digest=HashedReader(response)
            with io.TextIOWrapper(gzip.GzipFile(fileobj=io.BufferedReader(digest)),encoding="utf8") as stream,(a.out/"predictions.bed").open("w") as output:
                hdr=stream.readline().rstrip("\n").split("\t")
                idx=[hdr.index(k) for k in ["chr","start","end","TargetGene",SCORE]]
                for line in stream:
                    r=line.rstrip("\n").split("\t");c,s,e,g,v=[r[i] for i in idx]
                    prof["submitted"]+=1
                    if g not in tss_ref:continue
                    if v in {"NA","NaN","","."} or not math.isfinite(float(v)):
                        prof["missing_or_nonfinite_score"]+=1
                        continue
                    peak=(c,s,e)
                    first_by_peak.setdefault(peak,(g,v))
                    if float(v)<CUTOFF:continue
                    high_peaks.add(peak)
                    output.write("\t".join([c,s,e,"K562",g,v])+"\n");prof["eligible_threshold_and_universe"]+=1
            prof.update(url=URL,source_sha256=digest.digest.hexdigest(),source_bytes=digest.bytes,
                        source_last_modified=response.headers.get("Last-Modified"),source_etag=response.headers.get("ETag"),
                        full_source_size_header=response.headers.get("Content-Length"))
            if prof["full_source_size_header"] and int(prof["full_source_size_header"])!=digest.bytes:raise ValueError("Incomplete public stream")
        with (a.out/"predictions-fixed-and-all-peaks.bed").open("w") as combined:
            with (a.out/"predictions.bed").open() as accepted:
                import shutil
                shutil.copyfileobj(accepted,combined)
            for peak,(g,v) in first_by_peak.items():
                if peak not in high_peaks:combined.write("\t".join([*peak,"K562",g,v])+"\n")
        prof["distinct_peaks_any_score"]=len(first_by_peak)
        prof["distinct_peaks_at_or_above_threshold"]=len(high_peaks)
        (a.out/"prediction-projection.json").write_text(json.dumps(prof,indent=2)+"\n")
    parts=defaultdict(list)
    for row in csv.reader((ref/"PartitionCombined.bed").open(),delimiter="\t"):
        if row[3] in {"ABC","AllPeaks","Other","OtherIntron"}:parts[row[0]].append((int(row[1]),int(row[2])))
    regions={c:sorted(r) for c,r in parts.items()};starts={c:[x[0] for x in rows] for c,rows in regions.items()}
    rows=set();stats=defaultdict(int)
    with gzip.open(a.eqtl,"rt") as f:
        for v in csv.DictReader(f,delimiter="\t"):
            tissue=v["tissue"];g=v["gene_hgnc"];c=v["chr"];s=int(v["start"]);e=int(v["end"])
            if tissue not in {"blood","spleen"}:continue
            stats["released_rows_in_matched_tissues"]+=1
            if float(v["pip"])<.5 or g not in tss_ref or g not in method_genes:continue
            if e!=s+1:raise ValueError("Unexpected eQTL variant span")
            j=bisect_right(starts.get(c,[]),s)-1
            if j<0 or regions[c][j][1]<=s:continue
            d=abs(tss_ref[g]-s)/1000
            bin_=next((b for b in BINS if 0<d<=b),0)
            rows.add((c,s,e,v["varID_hg38"],g,tissue,v["pip"],bin_))
    with (a.out/"variants.bed").open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerows(sorted(rows))
    with (a.out/"map.tsv").open("w") as f:f.write("tissue\tbiosample\nblood\tK562\nspleen\tK562\n")
    stats["eligible_rows"]=len(rows)
    (a.out/"variant-projection.json").write_text(json.dumps(dict(stats),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--predictions",action="store_true")
    for k in ["source","eqtl","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
