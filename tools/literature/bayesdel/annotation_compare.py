"""P174 published BayesDel scores against direct author tabix, direct UCSC track values and packaged output.

Requires the public Supplementary Table S5 numerical transcription, the native feature runtime's documented GRCh37
noAF source and indexed UCSC track/FASTA subset. The two Flavors of a variant prediction are kept separate.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def sha(path):
    with path.open("rb") as f:
        h=hashlib.sha256()
        for part in iter(lambda:f.read(1024*1024),b""): h.update(part)
        return h.hexdigest()


def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def write(path,fields,rows):
    with path.open("w") as f:
        out=csv.writer(f,delimiter="\t",lineterminator="\n");out.writerow(fields);out.writerows(rows)


def source(a):
    w=a.work;d=w/"data"
    published=read(d/"S5.tsv")
    assert len(published)==11
    for build,chrom,pos in [("37","hg19_chr","hg19_pos"),("38","chr","pos")]:
        write(d/("queries-"+build+".tsv"),["chrom","pos","ref","alt","id"],
              [[r[chrom],r[pos],r["ref"],r["alt"],"KDM2A-"+str(i)] for i,r in enumerate(published,1)])
    full=a.original/"P103/BayesDel_170824_noAF.GRCh37.gz"
    def query(row,chrom,pos):
        raw=subprocess.check_output(["tabix",str(full),row[chrom]+":"+row[pos]+"-"+row[pos]],text=True)
        line,=[s for s in raw.splitlines() if s.split("\t")[2:4]==[row["ref"],row["alt"]]]
        return line
    raw=[query(r,"hg19_chr","hg19_pos") for r in published]
    (d/"GRCh37-noAF.tsv").write_text("#Chr\tStart\tref\talt\tBayesDel_nsfp33a_noAF\n"+"\n".join(raw)+"\n")
    # Use the original release's immutable Tabix offsets and HTTP range-checking procedure.
    sys.path.insert(0,str(a.original)); old=sys.argv[:]; sys.argv=[sys.argv[0],str(a.original)]
    try:
        import original_data as original
        coords=[int(r["pos"]) for r in published]
        h38=original.indexed("GRCh38","11",min(coords),max(coords))
        (d/"GRCh38-noAF.tsv").write_text("#Chr\tStart\tref\talt\tBayesDel_nsfp33a_noAF\n"+"\n".join(h38)+"\n")
    finally:sys.argv=old
    write(d/"dbnsfp-study.tsv",["#chr","pos(1-based)","ref","alt",
          "BayesDel_addAF_score","BayesDel_addAF_rankscore","BayesDel_addAF_pred","BayesDel_noAF_score","BayesDel_noAF_rankscore","BayesDel_noAF_pred"],
          [[r[k] for k in ["chr","pos","ref","alt","BayesDel_addAF_score","BayesDel_addAF_rankscore","BayesDel_addAF_pred","BayesDel_noAF_score","BayesDel_noAF_rankscore","BayesDel_noAF_pred"]] for r in published])
    (d/"source-transport.json").write_text(json.dumps(original.transport,indent=2)+"\n")

def reference_tracks(a):
    import pyBigWig
    d=a.work/"data";published=read(d/"S5.tsv")
    result=[]
    for flavor,prefix in [("addAF","MaxAF"),("noAF","NoAF")]:
        for alt in "ACGT":
            name=prefix+"BayesDelMut"+alt+".bw"
            uri="https://hgdownload.soe.ucsc.edu/gbdb/hg19/bayesDel/"+name
            with pyBigWig.open(uri) as direct:
                for r in published:
                    if r["alt"]!=alt:continue
                    pos=int(r["hg19_pos"]); value,=direct.values("chr"+r["hg19_chr"],pos-1,pos)
                    result.append([r["pos"],flavor,value,uri])
    assert len(result)==22
    write(d/"ucsc-direct.tsv",["grch38_pos","model","score","url"],result)


def compare(a):
    w=a.work;d=w/"data";published=read(d/"S5.tsv")
    direct={(r["grch38_pos"],r["model"]):float(r["score"]) for r in read(d/"ucsc-direct.tsv")}
    emit={}
    def call(label,table,build,source,model="both"):
        dest=w/a.output/label
        cmd=["java","-jar",str(a.jar),"bayesdel","annotate","--input",str(table),"--out",str(dest),"--build",build,"--model",model,*source]
        if not a.check_existing:
            proc=subprocess.run(cmd,capture_output=True,text=True)
            assert proc.returncode==0,(cmd,proc.stdout,proc.stderr)
        else:
            assert json.loads((dest/"analysis-status.json").read_text())["exit_code"]==0
        rows=read(dest/"annotations.tsv");assert len(rows)==len(published)
        return rows
    for label,table,build,opts,model in [
        ("author37",d/"queries-37.tsv","GRCh37",["--no-af",str(d/"GRCh37-noAF.tsv")],"noAF"),
        ("author38",d/"queries-38.tsv","GRCh38",["--no-af",str(d/"GRCh38-noAF.tsv")],"noAF"),
        ("dbnsfp",d/"queries-38.tsv","GRCh38",["--dbnsfp",str(d/"dbnsfp-study.tsv")],"both"),
        ("ucsc",d/"queries-37.tsv","GRCh37",["--tracks",str(a.original/"data/tracks"),"--reference",str(a.original/"data/GRCh37.fa")],"both")]:
        rows=call(label,table,build,opts,model)
        flavors=["noAF"] if model=="noAF" else ["addAF","noAF"]
        score_errors=[];rank_errors=[];exact_pred=0
        for r,p in zip(rows,published):
            assert r["ref"]==p["ref"] and r["alt"]==p["alt"] and r["id"]=="KDM2A-"+str(len(score_errors)//len(flavors)+1)
            coordinate=p["hg19_pos"] if build=="GRCh37" else p["pos"]
            assert r["pos"]==coordinate and r["chrom"].removeprefix("chr")=="11"
            for flavor in flavors:
                assert r[flavor+"_status"]=="scored",r
                got=float(r[flavor]); original=float(p["BayesDel_"+flavor+"_score"])
                score_errors.append(abs(got-original))
                if label=="ucsc": assert got==direct[p["pos"],flavor]
                if label=="dbnsfp":
                    rank_errors.append(abs(float(r[flavor+"_rankscore"])-float(p["BayesDel_"+flavor+"_rankscore"])))
                    assert r[flavor+"_pred"]==p["BayesDel_"+flavor+"_pred"];exact_pred+=1
        assert max(score_errors)<(4e-8 if label=="ucsc" else 1e-12)
        emit[label]=dict(alleles=len(rows),scores=len(score_errors),maximum_absolute_published_score_difference=max(score_errors),
                         query_table_sha256=sha(table),
                         source_table_sha256=sha(Path(opts[1])) if label!="ucsc" else None,raw_rankscore_comparisons=len(rank_errors),maximum_rankscore_error=max(rank_errors,default=0),
                         exact_source_D_T_fields=exact_pred)
    jar_hash = (json.loads((w/"ANNOTATION-STUDY.json").read_text())["jar_sha256"]
                if a.check_existing else sha(a.jar))
    report=dict(status="PASS",jar_sha256=jar_hash,paper="P174",released_variants=11,profiles=emit,
                direct_allele_specific_UCSC_values_exact=22,source_published_supplement_sha256=sha(d/"S5.tsv"),
                scope="Published score annotation only. The dbNSFP schema check uses the paper's numerical Supplementary Table S5; the two independent references are the author scores and UCSC alternate-base tracks.")
    (w/"ANNOTATION-STUDY.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command",choices=["source","reference_tracks","compare"]);parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--original",type=Path);parser.add_argument("--jar",type=Path);parser.add_argument("--output",default="qualified")
    parser.add_argument("--check-existing",action="store_true",help="Recheck and enrich a completed measured run with the existing JAR-bound receipt.")
    args=parser.parse_args();globals()[args.command](args)
