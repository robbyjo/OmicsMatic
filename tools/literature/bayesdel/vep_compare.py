"""Compare packaged BayesDel VEP annotation to direct original calls and exact author score rows."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def vcf(path):
    calls = Counter()
    with path.open() as stream:
        for row in stream:
            if row.startswith("#"):
                continue
            chrom, pos, vid, ref, alt, _, _, info, *_ = row.rstrip("\n").split("\t")
            alts = alt.split(",")
            csq, = [v[4:] for v in info.split(";") if v.startswith("CSQ=")]
            for call in csq.split(","):
                allele, index, feature, consequence, score = call.split("|")
                calls[(chrom, pos, vid, ref, alts[int(index)-1], index, allele, feature, consequence, score)] += 1
    return calls


def compare(jar, work, score_dir, output):
    output.mkdir(mode=0o700)
    records = {}
    refs = work / "references"
    for model in ("addAF","noAF"):
        scores = score_dir / ("GRCh37-" + model + ".tsv.gz")
        with gzip.open(scores,"rt") as stream:
            assert next(stream).strip().endswith("_" + model)
            support = {(c,p,r,a):s for c,p,r,a,s in csv.reader(stream, delimiter="\t")}
        dest = output / model
        command = ["java","-jar",str(jar),"bayesdel","original","--input",str(work/"direct/variants.vcf"),
                   "--model",model,"--build","GRCh37","--scores",str(scores),"--reference",str(refs/"chr13.fa"),
                   "--gff",str(refs/"chr13.sorted.gff.gz"),"--out",str(dest)]
        proc = subprocess.run(command,capture_output=True,text=True,timeout=600)
        assert proc.returncode == 0, (proc.stderr, proc.stdout)
        direct = vcf(work/"direct"/("gff-"+model+".vcf"))
        assert direct == vcf(dest/"annotated.vcf")
        with (dest/"annotations.tsv").open() as stream:
            tab = csv.reader(stream, delimiter="\t"); assert len(next(tab))==10
            assert direct == Counter(tuple(row) for row in tab)
        represented = set()
        for chrom,p,vid,r,a,index,allele,feature,consequence,score in direct:
            key = (chrom,p,r,a)
            assert support[key] == score
            represented.add(key)
        assert len(represented)==len(support)
        records[model]=dict(variant_records=sum(1 for l in (work/"direct/variants.vcf").open() if not l.startswith("#")),
                            unique_alternates=len(represented),transcript_consequences=sum(direct.values()),
                            author_score_cells_identical=sum(direct.values()),score_source_sha256=sha(scores),
                            annotations_sha256=sha(dest/"annotations.tsv"),original_vcf_sha256=sha(work/"direct"/("gff-"+model+".vcf")),
                            packaged_vcf_sha256=sha(dest/"annotated.vcf"))
    report=dict(status="PASS",jar_sha256=sha(jar),vep="115.2",plugin=json.loads((refs/"sources.json").read_text())["plugin_commit"],
                input_vcf_sha256=sha(work/"direct/variants.vcf"),sources=json.loads((refs/"sources.json").read_text())["files"],
                profiles=records,method="Compared all records by allele number, REF/ALT, feature, consequence and exact score text, retaining duplicate entries. Source scores were independently read from original tabix-compatible text.")
    (output/"UPSTREAM-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","work","score_dir","new_output"): p.add_argument(key,type=Path)
    a=p.parse_args(); compare(a.jar.resolve(),a.work.resolve(),a.score_dir.resolve(),a.new_output.resolve())
