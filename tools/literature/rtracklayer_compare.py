"""Run the packaged study operations and check all records against package and author outputs."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import subprocess


def records(path):
    with Path(path).open(newline="") as source:
        return list(csv.DictReader(source,delimiter="\t"))


def same_table(left,right):
    a,b=records(left),records(right)
    if not a or a!=b:
        raise ValueError(f"Records or columns differ: {left} and {right}")
    return len(a)


def run(name,mode,edition,rscript,options,expected=0):
    cmd=["java","-jar","omicsmatic-0.4.1.jar","rtracklayer","--method",mode,"--rscript",str(rscript),
         "--edition",edition,"--out",name,*options]
    with Path(name+".log").open("x") as log:
        result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
    assert result.returncode==expected,(name,result.returncode)
    p=Path(name)
    if expected:
        assert (p/"WARNINGS.md").is_file() and not (p/"results").exists()
    else:
        assert (p/"results/summary.tsv").is_file()
    return result.returncode


def main(rscript):
    v="1.62.0"
    track=str(next(Path(".").glob("GSM*PolCTD.bigWig")))
    newer="/usr/bin/Rscript"
    Path("blocks.chain").write_text("chain 900 chrOld 1000 + 0 35 chrNew 1000 + 100 135 1\n10\t5\t5\n20\n\nchain 900 chrRev 100 + 0 10 chrNew 1000 - 20 30 2\n10\n\n")
    Path("blocks.tsv").write_text("id\tchrom\tstart\tend\tstrand\ncross\tchrOld\t1\t35\t+\ngap\tchrOld\t11\t15\t*\nsingle\tchrOld\t1\t1\t+\nreverse\tchrRev\t1\t1\t+\nunknown\tchr23\t1\t1\t*\n")
    Path("duplicated.tsv").write_text("RS\tCHR\tPOS\nrsA\tchrOld\t1\nrsA\tchrOld\t3\nabsent\tchr23\t2\n")
    Path("invalid.tsv").write_text("id\tchrom\tstart\tend\tstrand\nbad\tchr10\t100\t1\t*\n")
    profiles=[
        ("signal","import",v,rscript,["--bigwig",track,"--regions","regions.tsv"],0),
        ("pause","pausing",v,rscript,["--bigwig",track,"--genes","genes.tsv"],0),
        ("atlas","atlas-snps","1.72.0",newer,["--chain","hg19ToHg38.over.chain.gz","--snps","snps.tsv"],0),
        ("blocks","liftover","1.72.0",newer,["--chain","blocks.chain","--regions","blocks.tsv"],0),
        ("repeated","atlas-snps",v,rscript,["--chain","blocks.chain","--snps","duplicated.tsv"],0),
        ("invalid","import",v,rscript,["--bigwig",track,"--regions","invalid.tsv"],2),
        ("wrong-version","import",v,newer,["--bigwig",track],3),
        ("missing","import",v,"/absent-rtracklayer/Rscript",["--bigwig",track],3)]
    with ThreadPoolExecutor(4) as pool:
        runs=dict(zip([x[0] for x in profiles],pool.map(lambda x:run(*x),profiles)))
    if not Path("author-atlas.tsv").is_file():
        raise ValueError("Generate the independent reference first. Inspect author-reference.log.")
    signal=same_table("direct-signal.tsv","signal/results/signal.tsv")
    atlas=same_table("author-atlas.tsv","atlas/results/atlas-snps.tsv")
    original=records("author-pausing.tsv")
    calculated=records("pause/results/pausing.tsv")
    assert len(original)==len(calculated)>0
    error=0.0
    for a,b in zip(original,calculated):
        assert (a["id"],a["tss"],a["body"])==(b["id"],b["tss_count"],b["body_count"])
        x,y=float(a["pausing"]),float(b["pausing_index"])
        assert math.isclose(x,y,rel_tol=5e-14,abs_tol=1e-15),(a,b)
        error=max(error,abs(x-y)/max(abs(x),abs(y)))
    q=records("blocks/results/queries.tsv"); m=records("blocks/results/mappings.tsv")
    assert [int(x["mappings"]) for x in q]==[2,0,1,1,0]
    assert [(x["id"],x["start"],x["end"],x["strand"]) for x in m]==[
        ("cross","101","110","+"),("cross","116","135","+"),("single","101","101","+"),("reverse","980","980","-")]
    dup=records("repeated/results/atlas-snps.tsv")
    assert len(dup)==5 and [(x["chr_hg38"],x["pos_hg38"]) for x in dup if x["rsid"]=="absent"]==[("NA","NA")]
    assert sorted((x["POS_hg19"],x["pos_hg38"]) for x in dup if x["rsid"]=="rsA")==[("1","101"),("1","103"),("3","101"),("3","103")]
    with Path("omicsmatic-0.4.1.jar").open("rb") as jar:
        digest=hashlib.file_digest(jar,"sha256").hexdigest()
    study=dict(regions_signal_rows=signal,atlas_table_rows=atlas,atlas_queries=records("atlas/results/summary.tsv")[0],
               pausing_genes=len(calculated),pausing_zero_tss=sum(x["tss_count"]=="0" for x in calculated),
               pausing_zero_body=sum(x["body_count"]=="0" for x in calculated),max_relative_pausing_error=error,
               full_track_records=int(records("pause/results/summary.tsv")[0]["signal_intervals"]))
    result=dict(study=study,exit_codes=runs,control_map_counts=[int(x["mappings"]) for x in q],duplicate_join_rows=len(dup),
                packages={n:records(n+"/versions.tsv") for n in ["atlas","pause","signal"]},jar_sha256=digest)
    Path("comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(study))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rscript",required=True)
    main(parser.parse_args().rscript)
