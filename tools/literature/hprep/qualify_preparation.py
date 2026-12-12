"""Run the packaged MAPS stage-one preparation and compare all returned HPRep model fields."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def field_differences(columns, left, right, differences, maxima):
    for name, a, b in zip(columns, left, right):
        if a == b:
            continue
        try:
            x, y = float(a), float(b)
        except ValueError:
            differences[name] = differences.get(name, 0) + 1
            continue
        if math.isfinite(x) and math.isfinite(y):
            maxima[name] = max(maxima.get(name, 0.0), abs(x-y))
        if not math.isclose(x, y, abs_tol=1e-10, rel_tol=1e-10) and not (math.isnan(x) and math.isnan(y)):
            differences[name] = differences.get(name, 0) + 1


def indexed(path):
    with path.open() as f:
        table = csv.reader(f, delimiter="\t")
        columns = next(table)
        x, y = columns.index("bin1_mid"), columns.index("bin2_mid")
        values = {}
        for row in table:
            if len(row) != len(columns):
                raise ValueError("Wrong number of regression fields")
            key = (float(row[x]), float(row[y]))
            if key in values:
                raise ValueError(f"Duplicate contact {key} in {path.name}")
            values[key] = row
        return columns, values


def compare(source, actual):
    columns, reference = indexed(source)
    other_columns, native = indexed(actual)
    if columns != other_columns or columns[0] != "":
        raise ValueError("Regression table column names or unnamed original index differ")
    ordered_differences, ordered_maxima = {}, {}
    for a, b in zip(reference.values(), native.values()):
        field_differences(columns, a, b, ordered_differences, ordered_maxima)
    common = reference.keys() & native.keys()
    differences, maxima = {}, {}
    index_differences = 0
    for key in common:
        a, b = reference[key], native[key]
        index_differences += a[0] != b[0]
        field_differences(columns[1:], a[1:], b[1:], differences, maxima)
    return dict(source_rows=len(reference), native_rows=len(native), unique_coordinate_pairs_compared=len(common),
                source_only=len(reference)-len(common), native_only=len(native)-len(common), columns=len(columns),
                same_row_order=list(reference)==list(native), ordered_fields_out_of_tolerance=ordered_differences,
                ordered_maximum_absolute_difference=ordered_maxima, source_index_differences_by_coordinate=index_differences,
                keyed_scientific_fields_out_of_tolerance=differences, keyed_maximum_absolute_difference=maxima,
                source_sha256=digest(source),native_sha256=digest(actual))


def run(args):
    work=args.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    links=[]
    for source,suffix in [(args.long,"long.intra.bedpe"),(args.short,"shrt.vip.bed")]:
        target=work/(args.sample+".chr1."+suffix)
        target.symlink_to(source.resolve(strict=True))
        links.append(target)
    output=work/"native"
    try:
        with (work/"prepare.log").open("xb") as log:
            cmd=[args.java,"-Xmx4g","-jar",str(args.jar.resolve()),"maps","prepare","--dataset",args.sample,
                 "--bin-size","5000","--autosomes","1","--range","1000000","--peaks",str(args.peaks.resolve()),
                 "--features",str(args.features.resolve()),"--long-dir",str(work),"--short-dir",str(work),
                 "--out",str(output)]
            result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=False)
        if result.returncode!=0:
            raise ValueError("MAPS preparation returned "+str(result.returncode)+". Inspect prepare.log.")
        values={}
        for group in ("and","xor"):
            name=f"reg_raw.chr1.{args.sample}.5k.{group}"
            values[group]=compare(args.reference/name, output/name)
        ok=all(v["unique_coordinate_pairs_compared"]>0 and v["source_only"]==v["native_only"]==0
               and not v["keyed_scientific_fields_out_of_tolerance"] for v in values.values())
        report=dict(status="MATCHED_BY_GENOMIC_BIN_PAIR" if ok else "DIFFERENT",public_sample=args.sample,physical_chromosome="chr1",
                    jar_sha256=digest(args.jar),resolution=5000,range_bp=1000000,comparison=values,
                    scope="Complete results for chromosome 1 of one reconstructed depth-matched P046 library.")
        with (work/"COMPARISON.json").open("x") as f:
            json.dump(report,f,indent=2)
            f.write("\n")
        if not ok:raise ValueError("Scientific fields differ by genomic bin pair. See COMPARISON.json.")
    finally:
        for link,source in zip(links,(args.long,args.short)):
            if link.is_symlink() and link.resolve()==source.resolve():link.unlink()


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","long","short","peaks","features","reference","work"):
        ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--sample",required=True)
    ap.add_argument("--java",default="java")
    run(ap.parse_args())
