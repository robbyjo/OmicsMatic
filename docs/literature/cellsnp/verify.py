"""Check a packaged native cellsnp command against the frozen 1.2.2 synthetic comparison."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import runpy
import subprocess


def check(ok, detail):
    if not ok:
        raise RuntimeError(detail)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "work", "receipt"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--bam", type=Path, help="Also compare the exact aligned.bam from the reference run")
    parser.add_argument("--reference", type=Path, default=Path(__file__).with_name("expected.json"))
    args = parser.parse_args()
    work = args.work.resolve()
    receipt = args.receipt.resolve()
    check(not receipt.exists(), "Choose a new receipt path")
    jar = args.jar.resolve(strict=True)
    java = args.java.resolve(strict=True)
    ref = Path(__file__).resolve().with_name("reference.py")
    helpers = runpy.run_path(str(ref))
    collect, digest = helpers["collect"], helpers["digest"]
    jar_sha = digest(jar)
    oracle = json.loads(args.reference.read_text(encoding="utf-8"))
    check(hashlib.sha256(ref.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == oracle["reference_sha256"],
          "Reference script changed. Inspect and regenerate upstream results")
    check(oracle["cellsnp_sha256"] == "2bdde2d2d5cb50a5a4419597052064c8be81dda44c8a604b0e1f6d20dc36da36",
          "Wrong upstream executable")
    work.mkdir()
    sam, sites, barcodes = helpers["fixture"](work)
    check([digest(f) for f in [sam, sites, barcodes]] == oracle["fixture_sha256"], "Fixture drift")
    inputs = {"sam": sam}
    if args.bam:
        check(digest(args.bam) == oracle["bam_sha256"], "Use the reference fixture BAM only")
        inputs["bam"] = args.bam.resolve()
    zipped = work / "sites.vcf.gz"
    zipped.write_bytes(gzip.compress(sites.read_bytes(), mtime=0))

    def invoke(label, alignment, vcf, flags, expected=0, message=None):
        out = work / label
        proc = subprocess.run([java, "-jar", jar, "cellsnp", "count", "--bam", alignment, "--sites", vcf,
                               "--barcodes", barcodes, "--out", out, *flags, "--no-config", "--no-log"],
                              cwd=work, timeout=120, capture_output=True, text=True, errors="replace")
        check(proc.returncode == expected, f"{label} exit {proc.returncode}\n{proc.stdout}\n{proc.stderr}")
        status = json.loads((out / "analysis-status.json").read_text(encoding="utf-8"))
        check(status["exit_code"] == expected, status)
        if message:
            warning = (out / "WARNINGS.md").read_text(encoding="utf-8")
            check(message in warning and message in proc.stderr, warning)
        if expected:
            check(not list(out.rglob("cellSNP.*")), f"Partial matrices after {label}")
        return out

    cases = {"default": [], "all": ["--min-count", "1"], "inclusive": ["--min-count", "25"],
             "empty": ["--min-count", "26"], "corrected": ["--min-count", "1", "--umi-tag", "UB"]}
    check(set(cases) == oracle["cases"].keys(), "Reference cases differ")
    for fmt, alignment in inputs.items():
        for case, flags in cases.items():
            out = invoke(f"{fmt}-{case}", alignment, zipped if case == "inclusive" else sites, flags,
                         message="No sites passed" if case == "empty" else None)
            check((out / "cellSNP.base.vcf.gz").is_file(), "Missing compressed VCF")
            actual = collect(out)
            check(actual == oracle["cases"][case], f"{fmt} {case} mismatch {actual}")
    invalid = work / "invalid.vcf"
    invalid.write_bytes(sites.read_bytes().replace(b"\tA\tC\t", b"\tA\tC,G\t"))
    invoke("invalid", sam, invalid, [], 2, "FAIL2")
    invoke("unavailable", work / "missing.bam", sites, [], 3, "SKIP3")
    check(digest(jar) == jar_sha, "Packaged JAR changed")
    result = {"command": "cellsnp", "paper": "R004", "fixture": "synthetic human coordinates",
              "jar_sha256": jar_sha, "verifier_sha256": digest(Path(__file__)),
              "upstream": "cellsnp-lite 1.2.2 hb0d9459_3", "upstream_sha256": oracle["cellsnp_sha256"],
              "oracle_sha256": digest(args.reference), "reference_sha256": oracle["reference_sha256"],
              "formats": sorted(inputs), "matrices": ["AD", "DP", "OTH"],
              "exact_cases": {name: len(data["sites"]) for name, data in oracle["cases"].items()},
              "exit_checks": {"missing_alignment": 3, "multiallelic": 2}}
    with receipt.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, sort_keys=True, indent=2)
        stream.write("\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
