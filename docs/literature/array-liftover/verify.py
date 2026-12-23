# SPDX-License-Identifier: GPL-3.0-or-later
"""Recreate R047 array inputs and verify both VCF streams against CrossMap 0.2.7."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PLINK = HERE.parents[2] / "tools/literature/plink_vcf/verify.py"
FIX = runpy.run_path(str(HERE / "fixtures.py"))


def check(ok, what):
    if not ok:
        raise ValueError(what)


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def command(argv, expected=0):
    result = subprocess.run(argv, capture_output=True, timeout=1800)
    check(result.returncode == expected, (result.returncode, result.stderr[-700:]))
    return result.stderr


def inputs(vcfs):
    ref = json.loads((HERE.parent / "plink-vcf/RESULTS.json").read_text(encoding="utf8"))
    check(sha(PLINK) == ref["verifier_sha256"], "Check the pinned PLINK verifier")
    spec = ref["results"]["r047"]["chromosomes"]
    signature = runpy.run_path(str(PLINK))["signature"]
    check({p.stem for p in vcfs.glob("*.vcf")} == set(spec), "Different array file roster")
    for name, record in spec.items():
        check(signature(vcfs / (name + ".vcf")) == record, "PLINK sample or record mismatch " + name)
    return sum(r["fields"] for r in spec.values())


def data(path):
    with path.open("rb") as stream:
        for line in stream:
            if not line.startswith(b"#"):
                yield line.rstrip(b"\r\n")


def signature(path):
    h, rows = hashlib.sha256(), 0
    for line in data(path):
        h.update(line + b"\n")
        rows += 1
    return dict(rows=rows, sha256=h.hexdigest())


def check_outputs(vcfs, dest, reference):
    samples = inputs(vcfs)
    check(set(reference) == {p.name for p in vcfs.glob("*.vcf")}, "Incomplete reference")
    for category in ("mapped", "unmapped"):
        check({p.name for p in (dest/category).glob("*.vcf")} == set(reference), "Incomplete export")
        for name, streams in reference.items():
            check(signature(dest/category/name) == streams[category], f"CrossMap mismatch {category}/{name}")

    # Independently rejoin accepted and rejected records in the original order.
    counts, flags, mt, flagged = (collections.Counter() for _ in range(4))
    with (dest/"records.tsv").open(encoding="utf8", newline="") as f:
        audit = csv.DictReader(f, delimiter="\t")
        for chrom in [str(i) for i in range(1,23)] + ["X", "Y", "M"]:
            name = "chr" + chrom + ".vcf"
            yes, no = data(dest/"mapped"/name), data(dest/"unmapped"/name)
            for i, src in enumerate(data(vcfs/name), 1):
                record = next(audit, None)
                check(record and record["input"] == name[:-4] and int(record["record"]) == i, "Audit order")
                left = src.decode("ascii").split("\t", 5)
                keys = ("source_chrom", "source_pos", "id", "source_ref", "alt")
                check([record[k] for k in keys] == left[:5], "Wrong audit source")
                status = record["status"]
                counts[status] += 1
                if chrom == "M":
                    mt[status] += 1
                if status == "MAPPED":
                    fields = [record["target_chrom"], record["target_pos"], left[2],
                              record["target_ref"], left[4], left[5]]
                    check(next(yes, None) == "\t".join(fields).encode("ascii"), "Wrong accepted fields")
                    if record["review"]:
                        flags.update(record["review"].split(","))
                        flagged["records"] += 1
                else:
                    check(next(no, None) == src, "Wrong rejected row")
            check(next(yes, None) is None and next(no, None) is None, "Unexpected trailing row")
        check(next(audit, None) is None, "Unexpected audit row")
    with (dest/"mitochondrial.tsv").open(encoding="utf8", newline="") as f:
        cases = list(csv.DictReader(f, delimiter="\t"))
    check(len(cases) == sum(mt.values()) == 265, "Incomplete chrM review")
    check(all(r["unchanged_pos_check"] == "MATCH" and r["source_ref"] == r["unchanged_pos_ref"]
              and r["chain_source_length"] == "16571" and r["target_length"] == "16569"
              for r in cases), "Unexpected mitochondrial reference comparison")
    check(collections.Counter(r["status"] for r in cases) == mt, "Mitochondrial statuses")
    rejected = sum(counts.values()) - counts["MAPPED"]
    rejected_mt = len(cases) - mt["MAPPED"]
    with (dest/"summary.tsv").open(encoding="utf8", newline="") as f:
        summary = {row["metric"]: int(row["count"]) for row in csv.DictReader(f, delimiter="\t")}
    check(summary == dict(counts, **flags, TOTAL=sum(counts.values()),
                          MAPPED_NEEDING_REVIEW=flagged["records"], MITOCHONDRIAL=len(cases),
                          MITOCHONDRIAL_REJECTED=rejected_mt, MITOCHONDRIAL_UNCHANGED_REF_MATCH=len(cases),
                          NON_MITOCHONDRIAL_REJECTED=rejected-rejected_mt), "Count disagreement")
    check("mitochondrial.tsv" in (dest/"WARNINGS.md").read_text(), "Missing review warning")
    return dict(summary=summary, mitochondrial=dict(mt), record_streams=2*len(reference),
                genotype_fields=samples, rejected=rejected, reported_rejected=1896,
                difference=rejected-1896, original_participant_data=False)


def synthetic(cmd, root):
    root.mkdir()
    FIX["write"](root)
    args = ["--input",root/"input.vcf","--target",root/"target.fa","--chain",root/"chain.txt"]
    out = root / "projection"
    command([*cmd,*args,"--out",out])
    result = FIX["check"](root,out/"mapped.vcf",out/"unmapped.vcf")
    for value, code in [(root/"absent.fa", 3), (root/"input.vcf", 2)]:
        bad = root/f"invalid-{code}"
        if code == 3:
            control = [*args[:3],value,*args[4:]]
        else:
            # Append a malformed call after 22 valid markers.
            with value.open("ab") as f:
                f.write(b"1\t1\tbad\tC\tA\t.\t.\t.\tGT\t0/1\t0/2\n")
            control = args
        check(f"{'SKIP3' if code==3 else 'FAIL2'}".encode() in
              command([*cmd,*control,"--out",bad], code), "Missing diagnostic")
        check({p.name for p in bad.iterdir()} == {"manifest.yaml","WARNINGS.md","analysis-status.json"},
              "Unexpected published output on skip or failure")
    return result


def main(a):
    saved = json.loads((HERE/"RESULTS.json").read_text(encoding="utf8"))
    check(sha(a.chain) == saved["chain_sha256"] and sha(a.target) == saved["target_sha256"],
          "Use the declared chain and uncompressed target")
    check(bool(a.crossmap) == bool(a.python27), "Supply both --python27 and --crossmap, or neither")
    base = [a.java,"-Xmx2g","-jar",a.jar]
    cmd = [*base,"gwas-liftover","array-vcf","--no-log","--no-config"]
    root = a.work.resolve()
    root.mkdir()
    plink = runpy.run_path(str(PLINK))
    work = root/"calls"
    plink["generate"](a.markers.resolve(),work)
    vcfs = root/"r047"
    command([*base,"plink-tools","--task","vcf","--mode","r047","--genome-build","GRCh37",
             "--bed",work/"all.bed","--bim",work/"all.bim","--fam",work/"people.fam",
             "--ukb-qc",a.markers,"--out",vcfs,"--no-log","--no-config"])
    inputs(vcfs)
    if a.python27:
        check(sha(a.crossmap) == saved["original"]["script_sha256"], "Use the unmodified wheel script")
        for name, target in saved["records"].items():
            out = root/name
            command([a.python27,"-B",a.crossmap,"vcf",a.chain,vcfs/name,a.target,out])
            check(signature(out) == target["mapped"] and signature(Path(str(out)+".unmap")) == target["unmapped"],
                  f"Unexpected 0.2.7 result for {name}")
    check(synthetic(cmd,root/"synthetic") == saved["synthetic"], "Fixture result differs")
    command([*cmd,"--input",vcfs,"--chain",a.chain,"--target",a.target,"--out",root/"lifted"])
    results = check_outputs(vcfs,root/"lifted",saved["records"])
    check(results == saved["results"], "Release results differ")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("markers","target","chain","jar","work","crossmap","python27"):
        parser.add_argument("--"+key,type=Path,required=key not in ("crossmap","python27"))
    parser.add_argument("--java",default="java")
    try:
        main(parser.parse_args())
    except FileNotFoundError as exc:
        print("SKIP3. Restore the missing runtime, reference or input.",exc,file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, AssertionError, subprocess.SubprocessError) as exc:
        print("FAIL2. Check the reference versions and use a new work directory.",exc,file=sys.stderr)
        sys.exit(2)
