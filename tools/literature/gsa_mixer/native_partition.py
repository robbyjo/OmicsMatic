"""Compare native partitioning of upstream per-SNP model output with original GSA-MiXeR set statistics."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import struct
import sys


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1 << 20),b""):
            h.update(block)
    return h.hexdigest()


def table(path):
    with path.open() as source:
        rows = list(csv.DictReader(source,delimiter="\t"))
    keyed = {r["GO"]:r for r in rows}
    assert len(keyed) == len(rows)
    return keyed


def value(text):
    return math.nan if text in (None,"","NA","NaN") else float(text)


def compare_field(reference, native, field, reltol, abstol):
    mismatches = []
    absmax = scaledmax = 0.0
    finite = nonfinite = 0
    for name, ref in reference.items():
        x = value(ref[field])
        y = value(native[name][field])
        if not (math.isfinite(x) and math.isfinite(y)):
            if (math.isnan(x) and math.isnan(y)) or x == y:
                nonfinite += 1
            else:
                mismatches.append([name,str(x),str(y)])
            continue
        finite += 1
        delta = abs(x-y)
        absmax = max(absmax,delta)
        scaledmax = max(scaledmax,delta / max(abs(x),abstol/reltol))
        if not math.isclose(x,y,rel_tol=reltol,abs_tol=abstol):
            mismatches.append([name,x,y])
    return dict(finite=finite, matching_nonfinite=nonfinite, maximum_absolute_difference=absmax,
                maximum_scaled_difference=scaledmax, relative_tolerance=reltol, absolute_tolerance=abstol,
                disagreements=len(mismatches), examples=mismatches[:6])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("jar","full","baseline","bim","sets","original","out","work"):
        parser.add_argument("--"+opt,type=Path,required=True)
    parser.add_argument("--draws",type=Path)
    parser.add_argument("--exclude-ranges", default="[]")
    parser.add_argument("--extend-bp",type=int,default=10000)
    parser.add_argument("--label",required=True)
    a = parser.parse_args()
    a.work.mkdir(parents=True,exist_ok=False)
    run = ["java","-jar",str(a.jar),"gsa-mixer","partition","--full-snps",str(a.full),"--baseline-snps",str(a.baseline),
           "--bim",str(a.bim),"--sets",str(a.sets),"--extend-bp",str(a.extend_bp),"--exclude-ranges",a.exclude_ranges,
           "--out",str(a.work/"java")]
    if a.draws:
        run += ["--draws",str(a.draws)]
    with (a.work/"java.log").open("w") as log:
        subprocess.run(run,stdout=log,stderr=subprocess.STDOUT,check=True)
    reference = table(a.original); native = table(a.work/"java"/"partition.tsv")
    assert reference.keys() == native.keys()
    annotation_counts = sum(value(row["NGENES"]) == value(native[gene]["NGENES"]) or
                            (math.isnan(value(row["NGENES"])) and math.isnan(value(native[gene]["NGENES"])))
                            for gene,row in reference.items())
    # Upstream scipy sparse products accumulate full-model and heterozygosity terms in float32.
    # Java accumulates the exported decimal values in double precision.
    fields = {"h2":(3e-5,2e-10), "h2_base":(3e-5,2e-10), "enrich":(4e-5,2e-8), "snps":(3e-5,2e-5)}
    if a.draws:
        fields.update({"se_h2":(3e-5,2e-10), "se_enrich":(4e-5,2e-8)})
    sums = {field:compare_field(reference,native,field,*tol) for field,tol in fields.items()}
    # The original writes float32 heterozygosity totals using its short decimal representation.
    float_matches = sum(struct.pack("!f",float(row["snps"])) == struct.pack("!f",float(native[name]["snps"]))
                        for name,row in reference.items())
    sums["snps"]["same_float32_value"] = float_matches
    ok = float_matches == len(reference) and annotation_counts == len(reference) and all(s["disagreements"] == 0 for s in sums.values())
    if not a.draws:
        assert all(math.isnan(value(row[c])) for row in native.values() for c in ["se_h2","se_enrich"])
    source_hashes = {name:sha(p) for name,p in vars(a).items() if name in ["jar","full","baseline","bim","sets","original","draws"] and p}
    out = dict(status="PASS" if ok else "DIFFERENCES",study=a.label,matching_GO_categories=len(reference),matching_gene_counts=annotation_counts,
               variants=sum(1 for l in a.bim.open() if l.strip()),exclusions=a.exclude_ranges,gene_window_bp=a.extend_bp,
               source_sha256=source_hashes,statistics=sums,posterior_source="original per-SNP draws" if a.draws else "unavailable; native uncertainty left undefined")
    a.out.write_text(json.dumps(out,indent=2)+"\n")
    print(a.label,out["status"],len(reference),{f:x["disagreements"] for f,x in sums.items()})
    return int(not ok)


if __name__ == "__main__":
    sys.exit(main())
