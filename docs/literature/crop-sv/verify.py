"""Compare P248 call and filter operations with direct releases on synthetic records, then check merging."""

import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile


def fixture(d, has_sv=True, mode="hifi"):
    import random

    rng = random.Random(7782)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    seq = dna(16000)
    sample = "TEST"
    movie = "m64000_191218_000000"
    rg = "abcddcba"
    ref = d / "reference.fa"
    ref.write_text(">chr1\n" + "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70)) + "\n")
    (d / "test.bed").write_text("chr1\t6100\t6160\n")
    ins = dna(82)
    with (d / "test.sam").open("w") as f:
        f.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:16000\n")
        f.write(
            "@RG\tID:"
            + rg
            + "\tSM:"
            + sample
            + "\tPL:PACBIO\tPU:"
            + movie
            + "\tDS:READTYPE:"
            + ("CCS" if mode == "hifi" else "SUBREAD")
            + "\n"
        )
        for i in range(24):
            offset = 200 + i * 7
            alt = has_sv and i % 3 != 0
            read = seq[offset:4000] + (seq[4090:8900] + ins if alt else seq[4000:8900]) + seq[8900:14700]
            cigar = f"{4000 - offset}M90D4810M82I5800M" if alt else f"{14700 - offset}M"
            name = movie + "/" + str(i + 1) + ("/ccs" if mode == "hifi" else "/0_" + str(len(read)))
            f.write(
                "\t".join(
                    [
                        name,
                        str(16 if i % 2 else 0),
                        "chr1",
                        str(offset + 1),
                        "60",
                        cigar,
                        "*",
                        "0",
                        "0",
                        read,
                        "I" * len(read),
                        "RG:Z:" + rg,
                        "NM:i:" + ("172" if alt else "0"),
                    ]
                )
                + "\n"
            )
    for cmd in [
        ["samtools", "faidx", "reference.fa"],
        ["samtools", "view", "-b", "-o", "reads.bam", "test.sam"],
        ["samtools", "index", "reads.bam"],
    ]:
        subprocess.run(cmd, cwd=d, check=True)


FLAGS = "--max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5".split()


def direct(home, caller, d):
    program = home / "bin" / ("cuteSV" if caller == "cutesv" else "svim")
    if caller == "cutesv":
        (d / "scratch").mkdir()
        cmd = [program, "reads.bam", "reference.fa", "raw.vcf", "scratch", *FLAGS, "--threads", "1"]
        result = d / "raw.vcf"
    else:
        cmd = [program, "alignment", "--sample", "TEST", "scratch", "reads.bam", "reference.fa"]
        result = d / "scratch/variants.vcf"
    z = subprocess.run(cmd, cwd=d, capture_output=True, timeout=80)
    if z.returncode or not result.is_file():
        raise RuntimeError((z.returncode, z.stderr[-1400:]))
    return result


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sha(p):
    return digest(p.read_bytes())


def table(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def stable(p):
    lines = p.read_bytes().splitlines(keepends=True)
    assert sum(l.startswith(b"##fileDate=") for l in lines) == 1
    return b"".join(l for l in lines if not l.startswith(b"##fileDate="))


def records(p):
    return [s for s in p.read_text().splitlines() if not s.startswith("#")]


def independent(path, caller):
    # Use bcftools on the direct output before applying the study length rules.
    expr = "INFO/RE>=4" if caller == "cutesv" else "QUAL>=10 && FORMAT/DP>=4"
    command = ["bcftools", "view", "-H", "-i", expr, path]
    out = subprocess.run(command, capture_output=True, text=True, check=True).stdout
    selected = []
    for row in out.splitlines():
        fields = row.split("\t")
        data = dict(t.split("=", 1) for t in fields[7].split(";") if "=" in t)
        if fields[6] != "PASS" or data["SVTYPE"] == "BND":
            continue
        length = (
            abs(int(data["END"]) - int(fields[1]))
            if caller == "svim" and data["SVTYPE"] == "INV"
            else abs(int(data["SVLEN"]))
        )
        if 0 < length < 20000:
            selected.append(fields[2])
    return selected


def execute(a, d, args, code=0):
    result = subprocess.run(
        [a.java, "-jar", a.jar, *args, "--no-config"], cwd=d, capture_output=True, text=True, timeout=200
    )
    assert result.returncode == code, (args, result.returncode, result.stderr[-720:])
    if code:
        assert ("SKIP3" if code == 3 else "FAIL2") in result.stderr


def check(a, d, caller, kind):
    pos = kind != "empty"
    case = d / (caller + "-" + kind)
    case.mkdir()
    fixture(case, pos, "clr" if kind == "clr" else "hifi")
    original = direct(a.direct, caller, case)
    inputs = [case / f for f in ("reference.fa", "reference.fa.fai", "reads.bam", "reads.bam.bai")]
    initial = [sha(p) for p in inputs]
    params = ["--caller", caller] + (["--sample", "TEST"] if caller == "svim" else [])
    opts = [
        "crop-sv",
        "call",
        *params,
        "--bam",
        "reads.bam",
        "--reference",
        "reference.fa",
        "--runtime",
        a.runtime,
    ]
    execute(a, case, [*opts, "--out", "calls"])
    out = case / "calls"
    assert stable(original) == stable(out / "raw.vcf"), (caller, kind, "raw VCF mismatch")
    assert [sha(p) for p in inputs] == initial
    assert not (out / "run").exists()
    raw = records(original)
    kept = records(out / "filtered.vcf")
    assert len(raw) == len(kept) == (2 if pos else 0)
    assert raw == kept
    assert independent(original, caller) == [l.split("\t")[2] for l in kept]
    audit = table(out / "decisions.tsv")
    assert [x["id"] for x in audit] == [l.split("\t")[2] for l in raw]
    assert all(x["decision"] == "KEEP" for x in audit)
    if pos:
        assert [(x["svtype"], x["pos"], x["length"]) for x in audit] == [
            ("DEL", "4000", "90"),
            ("INS", "8900", "82"),
        ]
        if caller == "cutesv":
            assert all(x["re"] == "16" for x in audit)
        else:
            assert all(x["dp"] == "24" and float(x["qual"]) >= 10 for x in audit)
    (summary,) = table(out / "summary.tsv")
    assert int(summary["records"]) == len(raw) and int(summary["retained"]) == len(kept)
    assert summary["survivor_p248"] == ("input_check_passed" if pos else "NO_RESULT"), (
        out / "WARNINGS.md"
    ).read_text()
    status = json.loads((out / "analysis-status.json").read_text())["status"]
    assert status == ("completed" if pos else "NO_RESULT")
    if not pos:
        assert "NO_RESULT" in (out / "WARNINGS.md").read_text()
    execute(a, case, ["crop-sv", "filter", *params, "--vcf", original, "--out", "native"])
    assert stable(original) == stable(case / "native/filtered.vcf")
    for f in ("summary.tsv", "decisions.tsv"):
        assert (out / f).read_bytes() == (case / "native" / f).read_bytes()
    before = {f.name: sha(f) for f in out.iterdir()}
    execute(a, case, [*opts, "--out", "calls"], 2)
    assert before == {f.name: sha(f) for f in out.iterdir()}
    if kind == "events":
        execute(a, case, [*opts, "--bam-index", "absent.bai", "--out", "absent"], 3)
        (case / "wrong.fai").write_text("chr1\t15999\t6\t70\t71\n")
        execute(a, case, [*opts, "--fai", "wrong.fai", "--out", "wrong"], 2)
        for tag in ("absent", "wrong"):
            assert not any(
                (case / tag / f).exists() for f in ("run", "raw.vcf", "filtered.vcf", "decisions.tsv")
            )
    return dict(
        records=len(raw),
        status=status,
        collision_preserved=True,
        vcf_sha256_without_date=digest(stable(original)),
        decisions_sha256=sha(out / "decisions.tsv"),
    )


def merge_check(a, d):
    labels = ["cuteSV", "pbsv", "Sniffles", "SVIM", "SyRI"]
    lines = ["label\tpath\n"]
    for label in labels:
        if label in ("cuteSV", "SVIM"):
            path = label.lower() + "-events/calls/filtered.vcf"
        else:
            path = label + ".empty.vcf"
            (d / path).write_text(
                "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=16000>\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + label + "\n"
            )
        lines.append(label + "\t" + path + "\n")
    (d / "pairs.tsv").write_text("".join(lines))
    execute(
        a,
        d,
        [
            "survivor",
            "merge",
            "--profile",
            "p248",
            "--inputs",
            "pairs.tsv",
            "--runtime",
            a.merge,
            "--out",
            "combined",
        ],
    )
    support = table(d / "combined/support.tsv")
    assert len(support) == 2 and sorted(r["svtype"] for r in support) == ["DEL", "INS"], support
    assert all(
        r["support_vector"] == "10010" and r["supporting_inputs"] == "cuteSV,SVIM" for r in support
    ), support
    return dict(
        records=2,
        labels=labels,
        vectors=[r["support_vector"] for r in support],
        empty_inputs=["pbsv", "Sniffles", "SyRI"],
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java", default="java")
    for name in ("jar", "direct", "runtime", "merge", "out"):
        p.add_argument("--" + name, required=True, type=lambda s: Path(s).resolve())
    a = p.parse_args()
    if a.out.exists():
        p.error("Provide a new result file")
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[key] = "1"
    result = {"jar_sha256": sha(a.jar), "executables": {"merge": sha(a.merge / "SURVIVOR")}, "trials": {}}
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        os.environ["MPLCONFIGDIR"] = str(d)
        for name in ("cuteSV", "svim"):
            assert not (a.direct / "bin" / name).samefile(a.runtime / "bin" / name)
            for path, root in (("direct", a.direct), ("runtime", a.runtime)):
                result["executables"][path + "/" + name] = sha(root / "bin" / name)
            for kind in ("events", "clr", "empty"):
                key = name.lower()
                result["trials"][key + "-" + kind] = check(a, d, key, kind)
        result["merge"] = merge_check(a, d)
    result["controls"] = {"missing_index": "SKIP3", "wrong_fai": "FAIL2", "collision": "FAIL2"}
    with a.out.open("x") as f:
        json.dump(result, f, indent=2)


if __name__ == "__main__":
    main()
