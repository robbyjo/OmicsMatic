"""Compare complete TSS profiles with the original ataqv 1.0.0 executable."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def error(label, source, native):
    if source is None:
        if native != "NA":
            raise ValueError(f"{label}: expected source null, got {native}")
        return 0.
    value = float(native)
    if not math.isclose(source, value, rel_tol=2e-13, abs_tol=2e-13):
        raise ValueError(f"{label}: {source} != {value}")
    return abs(value-source)


def compare(args, case, bam, bed, extension, exclusions=(), pooled=True):
    stage = args.out / case
    stage.mkdir()
    raw = stage / "original.json"
    original = [args.ataqv, "--metrics-file", raw, "--tss-file", bed, "--tss-extension", str(extension)]
    native = ["java", "-jar", args.jar, "ataqv", "metrics", "--bam", bam, "--tss", bed,
              "--tss-extension", str(extension), "--out", stage / "native"]
    if pooled:
        original.extend(["--ignore-read-groups", "--name", "sample"])
        native.extend(["--ignore-read-groups", "--name", "sample"])
    for path in exclusions:
        original.extend(["--excluded-region-file", path])
        native.extend(["--exclude", path])
    for command, log in [(original + ["human", bam], "original.log"), (native, "native.log")]:
        with (stage / log).open("wb") as f:
            subprocess.run(command, check=True, stdout=f, stderr=subprocess.STDOUT)
    source = json.loads(raw.read_bytes())
    rows = table(stage / "native" / "metrics.tsv")
    profile = table(stage / "native" / "tss-profile.tsv")
    by_id = {r["group"]: r for r in rows}
    assert {r["metrics"]["name"] for r in source} == set(by_id)
    maximum = 0.
    for group in source:
        metrics = group["metrics"]
        g = metrics["name"]
        maximum = max(maximum, error(g, metrics["tss_enrichment"], by_id[g]["tss_enrichment"]))
        expected = metrics["tss_coverage"] or []
        assert len(profile) == len(expected)
        for r, (pos, value) in zip(profile, expected, strict=True):
            assert (int(r["profile_position"]), int(r["relative_position"])) == (pos, pos-extension-1)
            maximum = max(maximum, error(f"{case} {g} {pos}", value, r["normalized_coverage"]))
    return dict(case=case, groups=len(rows), profile_positions=len(profile),
                enrichment=[r["metrics"]["tss_enrichment"] for r in source],
                maximum_absolute_difference=maximum, bam_sha256=digest(bam), annotation_sha256=digest(bed))


def control_bam(out):
    sam = out / "control.sam"
    seq = "A" * 10
    records = [(f"n{i}", 99, i, 60, i+5, 15, "one") for i in range(1, 400, 10)]
    records.extend([
        ("repeat", 99, 161, 40, 171, 22, "one"), ("repeat", 147, 171, 40, 161, -22, "two"),
        ("repeat", 99, 200, 40, 300, 171, "two"), ("failedqc", 99|512, 157, 60, 170, 35, "two"),
        ("duplicate", 99|1024, 180, 60, 192, 27, "two"), ("secondary", 99|256, 160, 40, 180, 40, "one"),
        ("zero", 99, 170, 45, 170, 0, "two"), ("distant", 99, 650, 60, 20, -650, "one")])
    with sam.open("w") as f:
        print("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:10000\n@RG\tID:one\tSM:one\n@RG\tID:two\tSM:two",file=f)
        for name, flags, pos, q, mate, length, group in sorted(records, key=lambda x:x[2]):
            print(name,flags,"chr1",pos,q,"10M","=",mate,length,seq,"I"*10,"RG:Z:"+group,sep="\t",file=f)
    bam = out / "control.bam"
    subprocess.run(["samtools","view","-bo",bam,sam],check=True)
    subprocess.run(["samtools","index",bam],check=True)
    return bam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","ataqv","testdata","out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    bam = control_bam(args.out)
    receipts = []
    definitions = {
        "plus": [(200,201,"+")], "minus": [(200,201,"-")], "repeated": [(200,201,"+")]*2,
        "mixed_groups": [(200,201,"+"),(180,184,"-")], "before_origin": [(40,41,"+")],
        "origin": [(50,51,"+")], "early": [(60,61,"-"),(149,150,"+")], "zero_flank": [(2000,2001,"+")],
    }
    for case, sites in definitions.items():
        bed = args.out / (case+".bed")
        bed.write_text("".join(f"chr1\t{s}\t{e}\tx\t0\t{strand}\n" for s,e,strand in sites))
        receipts.append(compare(args,case,bam,bed,50,pooled=case!="mixed_groups"))
    for case, content in [("no_autosomal_sites","chrX\t200\t201\tx\t0\t+\n"),
                          ("mixed_missing_contig","chr2\t1000\t1001\tx\t0\t+\nchr1\t200\t201\ty\t0\t+\n")]:
        bed = args.out / (case+".bed")
        bed.write_text(content)
        receipts.append(compare(args,case,bam,bed,50))
    data = args.testdata
    for pooled in (False,True):
        receipts.append(compare(args,"human_pooled" if pooled else "human_groups",data/"test.bam",
                                data/"hg19.tss.refseq.bed.gz",1000,
                                [data/"exclude.dac.bed.gz",data/"exclude.duke.bed.gz"],pooled))
    result = dict(source_version="1.0.0", jar_sha256=digest(args.jar), binary_sha256=digest(args.ataqv), cases=receipts)
    (args.out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    print(f"Passed {len(receipts)} full-profile comparisons")


if __name__ == "__main__":
    main()
