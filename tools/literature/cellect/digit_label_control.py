"""Verify genuine source inputs with two technical labels containing zero through original LD and cache readback."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def execute(jar, flags, expected):
    run = subprocess.run(["java", "-Xmx512m", "-jar", str(jar), "cellect", *map(str,flags)],
                         text=True, capture_output=True)
    if run.returncode != expected:
        raise RuntimeError("Unexpected CLI exit. " + (run.stderr or run.stdout)[-1800:])
    return run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "reference", "source", "sumstats", "work", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    args.work.mkdir()
    with args.source.open("rb") as f:
        before=f.readline().rstrip(b"\r\n")
        if before != b"gene,ABC,ACBG":
            raise ValueError("Use the CELLECT 1.3.0 mousebrain-test.csv release fixture.")
        body=f.read()
    names=args.work/"renamed.csv"
    names.write_bytes(b"gene,CD40,0\n"+body)
    parent=args.work/"blocks"
    parent.mkdir()
    dest=parent/"chr1"
    execute(args.jar,["ld-scores","--chrom",1,"--specificity",names,"--reference",args.reference,"--out",dest],0)
    stats=json.loads((dest/"results/run.json").read_bytes())
    assert stats["annotations"] == ["CD40","0"]
    assert len(stats["outputs_sha256"]) == 9
    headers={}
    for label in stats["annotations"]:
        with gzip.open(dest/"results/scores"/("dataset__"+label+".1.l2.ldscore.gz"),"rt") as stream:
            headers[label]=next(csv.reader(stream,delimiter="\t"))[-1]
        assert headers[label] == label+"L2"
    attempt=args.work/"readback"
    result=execute(args.jar,["prioritize","--ld-scores",parent,"--sumstats",args.sumstats,
                            "--reference",args.reference,"--out",attempt],3)
    warning=(attempt/"WARNINGS.md").read_text()
    if "chr2/run.json" not in warning or "chr2/run.json" not in result.stderr or (attempt/"results").exists():
        raise ValueError("Expected a visible missing-chromosome-2 warning after successfully traversing both numeric chromosome-1 labels.")
    sha=hashlib.sha256()
    with args.jar.open("rb") as jar:
        for part in iter(lambda:jar.read(2**20),b""):
            sha.update(part)
    record={"jar_sha256":sha.hexdigest(),"original_source":"CELLECT 1.3.0 example/mousebrain-test.csv",
            "technical_cell_type_labels_only":list(headers),"complete_original_specificity_row_bytes_preserved":True,
            "chromosome1_original_scores":len(stats["outputs_sha256"]),"original_cell_type_ldscore_headers":headers,
            "cache_revalidated_chr1_and_reached_missing_chr2":True,"missing_chr2_exit":3,"scientific_results_absent_on_incomplete_cache":True}
    with args.out.open("x") as stream:
        stream.write(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    main()
