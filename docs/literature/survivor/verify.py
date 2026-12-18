"""Check the packaged SURVIVOR profiles against independent original builds on synthetic VCFs."""

import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def table(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def normalized(p):
    return re.sub(rb"^##fileDate=[^\n]*\n", b"", p.read_bytes(), flags=re.M)


def make_vcf(p, sample, events):
    head = (
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + sample
        + "\n"
    )
    lines = []
    for j, (start, length, typ, strands) in enumerate(events):
        length_signed = -length if typ == "DEL" else length
        end = start if typ == "INS" else start + length
        fields = [
            "chr1",
            str(start),
            sample + "_" + str(j),
            "N",
            "<" + typ + ">",
            "60",
            "PASS",
            f"SVTYPE={typ};END={end};SVLEN={length_signed};STRANDS={strands};RE=12",
            "GT:DR:DV",
            "0/1:8:12",
        ]
        lines.append("\t".join(fields) + "\n")
    p.write_text(head + "".join(lines))


PROFILES = {
    "p102-paper": ("103", "10 1 1 1 0 50", "contig pacbio"),
    "p102-script": ("103", "100 1 1 -1 -1 50", "contig pacbio"),
    "p102-contigs": ("103", "100 -1 1 1 -1 -1", "ref1 ref2 ref3"),
    "p102-reads": ("103", "10 1 1 1 0 50", "read1 read2 read3"),
    "p248": ("106", "1000 2 1 1 0 20", "cuteSV pbsv Sniffles SVIM SyRI"),
}


def events(i, profile, kind):
    if kind == "empty":
        return []
    if kind == "filtered":
        return [(5000, 15, "DEL", "+-")]
    if kind == "singletons":
        return [(5000 + i * 3000, 280, "DEL", "+-")]
    if profile == "p102-reads":
        return [(7000 + i * 2, 180, "DEL", "+-"), (18000 + i * 10, 220, "DEL", "+-")]
    result = [
        (1000 + i * 3, 222, "DEL", "+-"),
        (20000 + i * 48, 82, "INS", "-+"),
        (51000 + i, 90, "INV", "++" if i % 2 == 0 else "--"),
    ]
    if i == 0:
        result.append((75000, 640, "DEL", "+-"))
    return result


def check_vcf(path, labels, tag):
    raw = (path / "merged.vcf").read_text().splitlines()
    rows = [line.split("\t") for line in raw if not line.startswith("#")]
    out = table(path / "support.tsv")
    assert len(rows) == len(out)
    for f, rec in zip(rows, out):
        info = dict(v.split("=", 1) for v in f[7].split(";") if "=" in v)
        bits = info["SUPP_VEC"]
        assert rec["support_vector"] == bits and rec["support"] == info["SUPP"]
        assert rec["supporting_inputs"] == ",".join(name for name, b in zip(labels, bits) if b == "1")
        assert [rec[k] for k in ("chrom", "pos", "id")] == f[:3]
        assert [rec[k] for k in ("svtype", "chr2", "end", "length", "strands")] == [
            info[k] for k in ("SVTYPE", "CHR2", "END", "AVGLEN" if tag == "103" else "SVLEN", "STRANDS")
        ]
        assert int(info["SUPP"]) == bits.count("1") >= (2 if tag == "106" else 1)
    return [r["support_vector"] for r in out]


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java", default="java")
    for v in ("jar", "v103", "v106", "direct103", "direct106", "out"):
        p.add_argument("--" + v, type=lambda s: Path(s).resolve(), required=True)
    a = p.parse_args()
    if a.out.exists():
        p.error("Choose a new result path")
    files = {
        "direct103": a.direct103,
        "direct106": a.direct106,
        "runtime103": a.v103 / "SURVIVOR",
        "runtime106": a.v106 / "SURVIVOR",
    }
    for v in ("103", "106"):
        assert not files["direct" + v].samefile(files["runtime" + v])
    result = {
        "jar_sha256": sha(a.jar),
        "executables": {k: sha(v) for k, v in files.items()},
        "trials": {},
    }
    cases = [(k, "events") for k in PROFILES] + [
        ("p102-paper", "empty"),
        ("p248", "empty"),
        ("p248", "singletons"),
        ("p102-reads", "filtered"),
    ]
    for profile, kind in cases:
        tag, settings, names = PROFILES[profile]
        labels = names.split()
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            lines = ["label\tpath"]
            refs = []
            initial = []
            for j, label in enumerate(labels):
                ref = root / f"source{j + 1}.vcf"
                sample = "sample" if profile in ("p248", "p102-contigs") else label
                make_vcf(ref, sample, events(j, profile, kind))
                refs.append(ref.name)
                actual = root / f"input {j}.vcf.gz"
                actual.write_bytes(gzip.compress(ref.read_bytes().replace(b"\n", b"\r\n")))
                lines.append(f"{label}\t{actual.name}")
                initial.append(sha(actual))
            (root / "calls.tsv").write_text("\n".join(lines) + "\n")
            (root / "list.txt").write_text("\n".join(refs) + "\n")
            direct = [files["direct" + tag], "merge", "list.txt", *settings.split(), "merged.vcf"]
            subprocess.run(direct, cwd=root, capture_output=True, check=True, timeout=30)

            def invoke(dest, code=0, runtime=None):
                command = [
                    a.java,
                    "-jar",
                    a.jar,
                    "survivor",
                    "merge",
                    "--profile",
                    profile,
                    "--inputs",
                    "calls.tsv",
                    "--out",
                    dest,
                    "--runtime",
                    runtime or getattr(a, "v" + tag),
                    "--no-config",
                ]
                z = subprocess.run(command, cwd=root, capture_output=True, text=True, timeout=60)
                assert z.returncode == code, (profile, kind, z.returncode, z.stderr[-600:])
                if code:
                    assert f"{'FAIL2' if code == 2 else 'SKIP3'}" in z.stderr
                    if dest != "result":
                        assert not (root / dest / "merged.vcf").exists()
                        assert (
                            json.loads((root / dest / "analysis-status.json").read_text())["exit_code"]
                            == code
                        )

            invoke("result")
            d = root / "result"
            original = normalized(root / "merged.vcf")
            assert normalized(d / "merged.vcf") == original, (profile, kind)
            vectors = check_vcf(d, labels, tag)
            assert bool(vectors) == (kind == "events" and profile != "p102-contigs"), (profile, kind, vectors)
            if profile == "p102-contigs":
                assert "Diagnostic replay only" in (d / "WARNINGS.md").read_text()
                # Diagnostic control only. The archived support argument is -1.
                control = direct.copy()
                assert control[4] == "-1"
                control[4] = "1"
                control[-1] = "positive.vcf"
                subprocess.run(control, cwd=root, capture_output=True, check=True, timeout=30)
                result["contig_support_control"] = sum(
                    not line.startswith("#") for line in (root / "positive.vcf").read_text().splitlines()
                )
                assert result["contig_support_control"] > 0
            inputs = table(d / "inputs.tsv")
            assert [r["label"] for r in inputs] == labels
            assert (
                [r["sha256"] for r in inputs]
                == initial
                == [sha(root / f"input {j}.vcf.gz") for j in range(len(labels))]
            )
            assert [int(r["records"]) for r in inputs] == [
                len(events(i, profile, kind)) for i in range(len(labels))
            ]
            assert int(table(d / "summary.tsv")[0]["records"]) == len(vectors)
            status = json.loads((d / "analysis-status.json").read_text())["status"]
            assert status == ("completed" if vectors else "NO_RESULT")
            if not vectors:
                assert "NO_RESULT" in (d / "WARNINGS.md").read_text()
            before = {f.name: sha(f) for f in d.iterdir() if f.is_file()}
            invoke("result", 2)
            assert before == {f.name: sha(f) for f in d.iterdir() if f.is_file()}
            if kind == "events" and profile in ("p102-paper", "p248"):
                invoke("wrong", 2, a.v106 if tag == "103" else a.v103)
                invoke("missing", 3, root / "absent")
                if tag == "106":
                    make_vcf(root / "large", "sample", [(10000, 20000, "DEL", "+-")])
                    (root / "input 0.vcf.gz").write_bytes(gzip.compress((root / "large").read_bytes()))
                    invoke("limit", 2)
                    assert "20000" in (root / "limit" / "WARNINGS.md").read_text()
            result["trials"][profile + "-" + kind] = {
                "records": len(vectors),
                "vectors": vectors,
                "status": status,
                "collision_preserved": True,
                "vcf_sha256_without_date": hashlib.sha256(original).hexdigest(),
            }
    t = result["trials"]
    assert t["p102-paper-events"]["records"] > t["p102-script-events"]["records"]
    assert "11111" in t["p248-events"]["vectors"]
    result["controls"] = {"wrong_release": "FAIL2", "missing": "SKIP3", "p248_boundary": "FAIL2"}
    with a.out.open("x") as target:
        json.dump(result, target, indent=2)


if __name__ == "__main__":
    main()
