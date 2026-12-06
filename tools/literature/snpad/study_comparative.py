"""Check the complete published P025 comparative chromosome against the source table."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

from openpyxl import load_workbook


def reference_sums(vcf, bed):
    cmd = ["bcftools", "query", "-f", "[%GT\t%DP]\n"]
    if bed:
        cmd += ["-T", str(bed)]
    with subprocess.Popen(cmd + [str(vcf)], stdout=subprocess.PIPE, text=True) as proc:
        counts = dict(rows=0, hom_ref=0, heterozygous=0, hom_alt=0, missing=0,
                      depth_10_to_50=0, depth_10_to_50_het=0)
        for row in proc.stdout:
            gt, depth = row.rstrip().split("\t")
            a, b = gt.replace("|", "/").split("/")
            if "." in (a, b):
                kind = "missing"
            elif a != b:
                kind = "heterozygous"
            else:
                kind = "hom_ref" if a == "0" else "hom_alt"
            counts["rows"] += 1
            counts[kind] += 1
            if 10 <= int(depth) <= 50:
                counts["depth_10_to_50"] += 1
                counts["depth_10_to_50_het"] += int(kind == "heterozygous")
        assert proc.wait() == 0
    return counts


def compare(study, jar, out):
    source = study / "original-inputs/Vindija22"
    w = load_workbook(study / "original-inputs/P025-table3.xlsx", read_only=True, data_only=True)
    result = [(int(r[2]), int(r[3])) for r in w.worksheets[0].values
              if r[0] == "Vindija" and str(r[1]).lower().replace("chr", "").replace(".0", "") == "22"]
    assert len(result) == 1
    w.close()
    out.mkdir(exist_ok=True, parents=True, mode=0o700)
    vcf = source / "chr22_mq25_mapab100.vcf.gz"
    bed = source / "chr22_mask.bed.gz"
    published_het, published_total = result[0]
    answer = dict(published_table="S3.1, Vindija chromosome 22",
        published_heterozygous=published_het, published_total=published_total)
    for name, mask in [("masked", bed), ("all", None)]:
        dest = out / ("native-" + name)
        if not dest.exists():
            cmd = ["java", "-Xmx2g", "-jar", jar, "snpad", "heterozygosity", "--vcf", vcf, "--out", dest]
            if mask:
                cmd.extend(["--regions-bed", mask])
            subprocess.run(cmd, check=True)
        expected = reference_sums(vcf, mask)
        with (dest / "heterozygosity.tsv").open() as fp:
            native = list(csv.DictReader(fp, delimiter="\t"))
        assert len(native) == 2
        for row in native:
            for key in ("hom_ref", "heterozygous", "hom_alt", "missing"):
                assert int(row[key]) == expected[key]
            called = expected["rows"] - expected["missing"]
            assert int(row["called_diploid"]) == called
            assert abs(float(row["heterozygosity"]) - expected["heterozygous"]/called) <= 1e-15
        answer[name] = dict(**expected, entire_native_table_matches=True,
            difference_from_published_heterozygotes=expected["heterozygous"]-published_het,
            difference_from_published_total=expected["rows"]-expected["missing"]-published_total)
    return answer


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("study-dir", "jar", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    result = compare(a.study_dir, a.jar, a.out)
    (a.out / "comparative.json").write_text(json.dumps(result, indent=2) + "\n")
