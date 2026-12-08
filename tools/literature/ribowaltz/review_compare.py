"""Compare inference on genuine low-depth remappings against R, independent arithmetic and published results."""
import argparse
from collections import Counter
import concurrent.futures
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess


LIBRARIES={"mouse1":"mouse","mouse2":"mouse","mcf7":"human"}


def read(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def check_equal(x,y):
    if x==y:return 0
    if x in ["","NA","NaN","."] and y in ["","NA","NaN","."]:return 0
    delta=abs(float(x)-float(y))
    assert math.isfinite(delta) and delta<1e-10,(x,y)
    return delta


def compare(a,b,keys):
    def index(values):
        d={tuple(v[k] for k in keys):v for v in values};assert len(d)==len(values);return d
    a=index(a);b=index(b);assert set(a)==set(b),(keys,len(a),len(b),list(set(a)^set(b))[:5])
    fields=set(next(iter(a.values())))&set(next(iter(b.values())))
    delta=0
    for k,aa in a.items():
        for f in fields:
            delta=max(delta,check_equal(aa[f],b[k][f]))
    return dict(rows=len(a),fields=sorted(fields),field_comparisons=len(a)*len(fields),max_abs_difference=delta)


def fit(root,jar,expected):
    with jar.open("rb") as stream:
        assert hashlib.file_digest(stream,"sha256").hexdigest()==expected
    def profile(job):
        sample,flank=job
        out=root/"packaged"/f"{sample}-f{flank}"
        if out.exists():raise FileExistsError(out)
        args=["java","-Xmx3g","-jar",str(jar),"ribowaltz","profile","--reads",str(root/"mapping"/sample/"fragments.tsv.gz"),
              "--annotation",str(root/"mapping"/LIBRARIES[sample]/"annotation.tsv"),"--flanking",str(flank),"--out",str(out)]
        subprocess.run(args,check=True)
    (root/"packaged").mkdir(exist_ok=True)
    jobs=[(sample,flank) for sample in LIBRARIES for flank in (6,9)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(profile,jobs))


def terminal_codons(root,species):
    total=ordinary=0
    with gzip.open(root/"refs"/(species+".pc.fa.gz"),"rt") as f:
        b=None;seq=[]
        for row in f:
            if row.startswith(">"):
                if b:
                    total+=1;ordinary+="".join(seq)[b-3:b] in {"TAA","TAG","TGA"}
                hdr=row.rstrip().split("|")
                rng=next((s[4:] for s in hdr if s.startswith("CDS:")),None)
                b=int(rng.split("-")[1]) if rng else None;seq=[]
            else:seq.append(row.strip())
        if b:
            total+=1;ordinary+="".join(seq)[b-3:b] in {"TAA","TAG","TGA"}
    return dict(transcripts_with_CDS_bounds=total,terminal_triplet_stop_at_inclusive_CDS_end=ordinary)


def summarize(root,digest):
    published=json.loads((root/"published-offsets.json").read_text())
    papers=json.loads((root/"REVIEW-PUBLISHED.json").read_text())
    jobs={};totals=Counter()
    for sample,species in LIBRARIES.items():
        a={x["transcript"]:tuple(int(x[k]) for k in ["l_utr5","l_cds","l_utr3"]) for x in read(root/"mapping"/species/"annotation.tsv")}
        source="MCF7" if sample=="mcf7" else "mouse-brain"
        for flank in (6,9):
            tag=f"{sample}-f{flank}";orig=root/"original"/tag;pkg=root/"packaged"/tag
            tables={}
            for tab,keys in [("offsets",["sample","length"]),("sites",["sample","transcript","end5","end3"]),("frames",["sample","length","region","frame"]),("region-frames",["sample","region","frame"])]:
                direct=read(orig/(tab+(".tsv.gz" if tab=="sites" else ".tsv")))
                native=read(pkg/(tab+".tsv"))
                tables[tab]=compare(direct,native,keys)
                totals[tab+"_rows"]+=len(native);totals["field_comparisons"]+=tables[tab]["field_comparisons"]
            off={int(x["length"]):x for x in read(pkg/"offsets.tsv")}
            named=published[source]
            common=[k for k in off if str(k) in named]
            same=[k for k in common if all(int(off[k]["corrected_offset_from_"+end])==named[str(k)]["corrected"+end] for end in ("5","3"))]
            high=[k for k in common if named[str(k)]["read_percentage"]>=1]
            hist=orig/"historical-offsets.tsv"
            if hist.exists():
                old={int(x["length"]):x for x in read(hist)};assert old.keys()==off.keys()
                history=dict(lengths=len(old),same_corrected_pair=sum(all(check_equal_numeric(old[l]["adj_offset_from_"+end],off[l]["corrected_offset_from_"+end]) for end in ("5","3")) for l in old))
            else:
                history=dict(diagnostic=(orig/"historical-diagnostic.txt").read_text().strip())
            sites=read(pkg/"sites.tsv");frame=Counter();standalone_sites=0
            for r in sites:
                l=int(r["length"]);pos=int(r["psite"]);start=int(r["cds_start"]);stop=int(r["cds_stop"])
                assert int(r["end3"])-int(r["end5"])+1==l
                assert pos==int(r["end5"])+int(off[l]["corrected_offset_from_5"])==int(r["end3"])-int(off[l]["corrected_offset_from_3"])
                assert int(r["asite"])==pos+3 and int(r["esite"])==pos-3
                assert int(r["psite_from_start"])==pos-start and int(r["psite_from_stop"])==pos-stop
                region="5utr" if pos<start else "3utr" if pos>stop else "cds";assert r["psite_region"]==region
                standalone_sites+=1
                utr5,cds,utr3=a[r["transcript"]]
                if utr5>0 and utr3>0 and cds>0 and cds%3==0:
                    frame[l,{"5utr":"5' UTR","cds":"CDS","3utr":"3' UTR"}[region],(pos-start)%3]+=1
            for r in read(pkg/"frames.tsv"):
                k=(int(r["length"]),r["region"],int(r["frame"]))
                assert frame[k]==int(r["count"])
            regions=read(pkg/"region-frames.tsv")
            f0=next(float(r["scaled_count"]) for r in regions if r["region"]=="CDS" and r["frame"]=="0")
            paper_f0=papers["table3_and_table4_data"]["frame_zero_percent"][source]["riboWaltz"]
            jobs[tag]=dict(table_equivalence=tables,source_mode=(orig/"source-mode.txt").read_text().strip().splitlines(),
                  observed_sites=standalone_sites,frame_eligible_positions=sum(frame.values()),
                  common_published_lengths=sorted(common),matched_published_corrected_pairs=sorted(same),
                  published_at_least_one_percent_lengths=sorted(high),matched_at_least_one_percent=sorted(set(same)&set(high)),
                  historical_one_point_zero=history,CDS_frame_zero_percent=f0,published_CDS_frame_zero_percent=paper_f0,
                  difference_percentage_points=f0-paper_f0)
    out=dict(status="PASS_WITH_PUBLISHED_SUBSAMPLE_DIFFERENCES",jar_sha256=digest,profiles=jobs,total_comparisons=dict(totals),
             read_selection={s:json.loads((root/"mapping"/s/"measurement.json").read_text()) for s in LIBRARIES},
             stop_convention={s:terminal_codons(root,s) for s in ["mouse","human"]},
             source_period="PLOS 2018 paper; publication-era source 1.0.0 commit 5aad01774098ed1cc5796686c9ac254d71a64e61; independent original v2.0 and packaged Java",
             independence="Acquisition selected the first 500,000 measured reads per library with no result-driven sample or length selection; 6 and 9 nucleotide end exclusions reported separately.")
    (root/"REVIEW-COMPARISON.json").write_text(json.dumps(out,indent=2)+"\n")


def check_equal_numeric(a,b):
    return int(a)==int(float(b))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("operation",choices=["fit","compare"]);p.add_argument("stage",type=Path)
    p.add_argument("--jar",type=Path);p.add_argument("--sha256",required=True)
    opt=p.parse_args()
    if opt.operation=="compare":summarize(opt.stage.resolve(),opt.sha256)
    elif opt.jar:fit(opt.stage.resolve(),opt.jar.resolve(),opt.sha256)
    else:p.error("fit requires --jar")
