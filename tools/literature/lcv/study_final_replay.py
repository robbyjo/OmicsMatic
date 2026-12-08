"""Recheck all six prepared clinical profiles on the release JAR, including a quoted rsID control."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()


def replay(stage,jar,expected,trait):
    assert sha(jar)==expected
    base=stage/"analysis";root=base/"final";root.mkdir(exist_ok=True)
    prior=base/"packaged"/("fit-"+trait);out=root/trait
    source=base/"pairs"/(trait+".tsv.gz")
    if trait=="GORD":
        quoted=root/"GORD-quoted.tsv.gz"
        if not quoted.exists():
            with gzip.open(source,"rt") as src,gzip.open(quoted,"wt",compresslevel=1) as dst:
                reader=csv.DictReader(src,delimiter="\t");dst.write("\t".join(reader.fieldnames)+"\n")
                for row in reader:
                    row["SNP"]='"'+row["SNP"]+'"'
                    dst.write("\t".join(row[n] for n in reader.fieldnames)+"\n")
        source=quoted
    aligned=None
    if trait=="GORD":
        quoted_mdd=root/"MDD2025-quoted-munged.tsv.gz"
        # R write.table with quote=TRUE also quotes character column names and allele fields.
        with gzip.open(base/"MDD2025.munged.tsv.gz","rt") as src,gzip.open(quoted_mdd,"wt",compresslevel=1) as dst:
            reader=csv.DictReader(src,delimiter="\t");dst.write("\t".join('"'+col+'"' for col in reader.fieldnames)+"\n")
            for row in reader:
                dst.write("\t".join(row[k] if k=="Z" else '"'+row[k]+'"' for k in reader.fieldnames)+"\n")
        harm=root/"quoted-harmonization"
        with (root/"quoted-harmonization.log").open("w") as log:
            subprocess.run(["java","-Xmx5g","-jar",str(jar),"lcv","harmonize","--trait1",str(quoted_mdd),
                "--trait2",str(base/"GORD.munged.tsv.gz"),"--ld",str(base/"ld.tsv.gz"),"--out",str(harm)],
                check=True,stdout=log,stderr=subprocess.STDOUT)
        aligned={n:sha(harm/n)==sha(base/"packaged/harmonize-GORD"/n) for n in ("aligned.tsv","decisions.tsv")}
        assert all(aligned.values())
    with (root/(trait+".log")).open("w") as log:
        subprocess.run(["java","-Xmx5g","-jar",str(jar),"lcv","fit","--input",str(source),"--blocks","100","--out",str(out)],
                       check=True,stdout=log,stderr=subprocess.STDOUT)
    assert (out/"result.tsv").read_bytes()==(prior/"result.tsv").read_bytes()
    results=dict(trait=trait,source_rsids_quoted=trait=="GORD",result_byte_identical=True,
                 result_sha256=sha(out/"result.tsv"),jar_sha256=expected,quoted_harmonize_byte_identity=aligned)
    (root/(trait+".json")).write_text(json.dumps(results,indent=2)+"\n")


def finish(stage,expected):
    names=["GORD","GSD","IBS","PUD","GI-loading-weighted","GI-equal-weighted"]
    rows=[json.loads((stage/"analysis/final"/(n+".json")).read_bytes()) for n in names]
    assert all(x["jar_sha256"]==expected and x["result_byte_identical"] for x in rows)
    (stage/"STUDY-FINAL-REPLAY.json").write_text(json.dumps(dict(status="PASS",jar_sha256=expected,
         n_profiles=len(rows),parameter_estimates=60,results=rows),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha");p.add_argument("trait")
    a=p.parse_args();finish(a.stage,a.sha) if a.trait=="finish" else replay(a.stage,a.jar,a.sha,a.trait)
