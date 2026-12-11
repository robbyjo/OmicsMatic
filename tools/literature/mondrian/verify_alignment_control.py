"""Compare packaged Mondrian alignment products with the original CI tables and independent source-aligned cells."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import subprocess
from pathlib import Path


def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(file):
    with gzip.open(file, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
    assert len({r["cell_id"] for r in rows}) == len(rows)
    return list(reader.fieldnames), {r["cell_id"]: r for r in rows}


def compare(got, ref):
    ac, ar = table(got)
    bc, br = table(ref)
    assert set(ar) == set(br)
    matches = 0
    differences = []
    extra = sorted(set(ac)-set(bc))
    missing = sorted(set(bc)-set(ac))
    for cell in sorted(ar):
        for col in sorted(set(ac) & set(bc)):
            left, right = ar[cell][col], br[cell][col]
            if left == right:
                matches += 1
                continue
            try:
                if math.isclose(float(left),float(right),rel_tol=1e-5,abs_tol=0.001):
                    matches += 1
                    continue
            except ValueError:
                pass
            differences.append(dict(cell=cell, field=col, observed=left, published_control=right))
    return dict(rows=len(ar), actual_columns=len(ac), reference_columns=len(bc), compared_fields_per_row=len(set(ac)&set(bc)),
                within_tolerance_or_exact=matches, differences=differences, extra_columns=extra, missing_columns=missing,
                reference_sha256=digest(ref))


def alignments(file, samtools):
    subprocess.run([samtools,"quickcheck","-v",str(file)],check=True)
    records = subprocess.check_output([samtools,"view",str(file)]).decode().splitlines()
    by_cell = collections.defaultdict(collections.Counter)
    for rec in records:
        cols = rec.split("\t")
        cell, = [t[5:] for t in cols[11:] if t.startswith("CB:Z:")]
        # SAMtools merge may remap header-local program/read-group tag IDs.
        # Keep every alignment, flag, sequence, quality, coordinate and every other optional field.
        key = "\t".join(cols[:11] + sorted(t for t in cols[11:] if not t.startswith(("PG:","RG:"))))
        by_cell[cell][key] += 1
    return by_cell


def normalized_counts(group):
    result = {}
    for cell, records in sorted(group.items()):
        h=hashlib.sha256()
        for key, n in sorted(records.items()):
            h.update((str(n)+"\t"+key+"\n").encode())
        result[cell] = dict(records=sum(records.values()), semantic_sha256=h.hexdigest())
    return result


def primary_sam_records(groups):
    return {cell: sum(n for text,n in rows.items() if not int(text.split("\t",2)[1]) & 0x900)
            for cell,rows in groups.items()}


def main(args):
    products_dir=args.package/"products"
    product_map=json.loads((products_dir/"outputs.json").read_bytes())
    assert len(product_map)==15 and all(k.startswith("AlignmentWorkflow.") for k in product_map)
    files={k.removeprefix("AlignmentWorkflow."): products_dir/v for k,v in product_map.items()}
    assert all(f.is_file() and f.resolve().is_relative_to(products_dir.resolve()) for f in files.values())
    assert json.loads((args.package/'analysis-status.json').read_bytes())['exit_code']==0
    expected={k:args.expected/("alignment_"+k+".csv.gz") for k in ("metrics","gc_metrics")}
    metric_check={k:compare(files[k],f) for k,f in expected.items()}
    command=[str(args.source_comparator),"compare-alignment","--metrics",str(files["metrics"]),
             "--metrics_ref",str(expected["metrics"]),"--gc_metrics",str(files["gc_metrics"]),
             "--gc_metrics_ref",str(expected["gc_metrics"])]
    proc=subprocess.run(command,capture_output=True,text=True)
    original_comparator=dict(exit_code=proc.returncode,passes=proc.returncode==0)
    # Also retain a strict independent comparison for every common field and source-specific fields.
    all_groups=collections.defaultdict(collections.Counter); partitions={}
    for k in ("bam","control_bam","contaminated_bam"):
        by_cell=alignments(files[k],args.samtools);partitions[k]=normalized_counts(by_cell)
        for cell,records in by_cell.items():all_groups[cell].update(records)
    direct=collections.defaultdict(collections.Counter)
    for f in args.independent_aligned:
        for cell, records in alignments(f,args.samtools).items():direct[cell].update(records)
    assert direct and direct==all_groups
    counts=primary_sam_records(all_groups)
    expected_screen={"SA1090-A96213A-R22-C43":7462,"SA1090-A96213A-R20-C28":9576}
    assert counts == {"SA1090-A96213A-R22-C43":7420,"SA1090-A96213A-R20-C28":9560}
    _, measured=table(files["metrics"])
    assert all(int(measured[k]["fastqscreen_total_reads"])==n for k,n in expected_screen.items())
    assert metric_check["metrics"]["rows"]==2 and metric_check["gc_metrics"]["rows"]==3
    assert [k for k,r in partitions.items() if r] == ["control_bam"]
    summary=dict(status="PASS" if proc.returncode==0 else "SOURCE-CONTROL-DIFFERENCES",jar_sha256=digest(args.jar),wdl_sha256=digest(args.wdl),
                 source_input_sha256=digest(args.released_input),source_reference_comparator=original_comparator,
                 independent_reference_comparison=metric_check,declared_products_published=len(files),
                 source_img="quay.io/mondrianscwgs/alignment@sha256:aa737da0940a8987ecc0440b465905b7d447d4119263b45a33df2017fc68cfba",
                 paired_fastq_inputs={k:n//2 for k,n in expected_screen.items()},primary_alignments=counts,
                 complete_bam_partitions=partitions,independent_original_per_cell_bams_semantically_equal=True,
                 measured_cell_metrics={k:{f:m[f] for f in ["fastqscreen_total_reads","total_reads","total_mapped_reads",
                                         "median_insert_size","tss_enrichment_score"] if f in m} for k,m in measured.items()},
                 product_sha256={k:digest(v) for k,v in files.items()},
                 material_scope="Two original SA1090 author control cells aligned to the released three-chromosome reference. The original P011 population BAMs and software identity are separate.")
    with args.out.open("x",encoding="utf-8") as out:json.dump(summary,out,indent=2);out.write("\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("package","expected","source-comparator","jar","wdl","released-input","out"):
        ap.add_argument("--"+k,type=Path,required=True)
    ap.add_argument("--independent-aligned",nargs="+",type=Path,required=True)
    ap.add_argument("--samtools",default="samtools")
    main(ap.parse_args())
