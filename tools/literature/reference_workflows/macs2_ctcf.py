"""Compare packaged MACS2 and a pinned direct release on six public CTCF files."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.error
import urllib.request


def checksum(file):
    with file.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def verify_inputs(args, manifest):
    if not args.jar.is_file() or not shutil.which("java") or not args.executable.is_file():
        raise FileNotFoundError("Supply --jar and --executable and put Java on PATH.")
    version = subprocess.check_output([args.executable, "--version"], text=True).strip()
    if version != "macs2 " + args.version:
        raise FileNotFoundError(f"Expected macs2 {args.version}, found {version}. Select the matching executable.")
    if args.out.exists():
        raise ValueError("Supply a new, unused output directory.")
    args.inputs.mkdir(parents=True, exist_ok=True)
    for filename, source in manifest["files"].items():
        if Path(filename).name != filename or not filename.startswith("CTCF_"):
            raise ValueError("Invalid CTCF input filename")
        path = args.inputs / filename
        url = source["public_url"]
        if not url.startswith("https://raw.githubusercontent.com/macs3-project/MACS/"):
            raise ValueError("Unexpected source for " + filename)
        if not path.is_file():
            if not args.download:
                raise FileNotFoundError(f"Supply {path} from {url} or pass --download.")
            with urllib.request.urlopen(url, timeout=60) as response:
                raw = response.read(source["size"] + 1)
            if len(raw) != source["size"] or hashlib.sha256(raw).hexdigest() != source["sha256"]:
                raise ValueError("Downloaded bytes differ for " + filename)
            with path.open("xb") as handle:
                handle.write(raw)
        if path.stat().st_size != source["size"] or checksum(path) != source["sha256"]:
            raise ValueError(f"Checksum mismatch. Check the source version for {path}.")


def call(command, folder):
    folder.mkdir()
    log = folder / "execution.log"
    with log.open("w") as handle:
        result = subprocess.run(command, cwd=folder, stdout=handle, stderr=subprocess.STDOUT, timeout=300)
    if result.returncode == 3:
        raise FileNotFoundError(f"Missing runtime or input. Inspect {log}.")
    if result.returncode:
        raise ValueError(f"Exit {result.returncode}. Inspect {log}.")


def compare(args, name, fmt, kind, expected):
    fragment = {"BED": "SE_{}_chr22_50k.bed.gz", "BAMPE": "PE_{}_chr22_50k.bam",
                "BEDPE": "PE_{}_chr22_50k.bedpe.gz"}[fmt]
    treatment = args.inputs / ("CTCF_" + fragment.format("ChIP"))
    control = args.inputs / ("CTCF_" + fragment.format("CTRL"))
    direct = args.out / (name + "-direct")
    run = args.out / (name + "-wrapped")
    wrapped = run / "products"
    original = [args.executable, "callpeak", "-t", treatment, "-c", control, "-g", "hs",
                "-f", fmt, "-q", "0.01", "--keep-dup", "all", "-n", "peaks", "--outdir", "."]
    adapter = ["java", "-jar", args.jar, "macs2", "callpeak-original", "--treatment", treatment,
               "--control", control, "--genome-size", "hs", "--format", fmt, "--qvalue", "0.01",
               "--keep-dup", "all", "--expected-version", args.version, "--executable", args.executable,
               "--out", wrapped, "--no-log", "--no-config"]
    if fmt == "BED":
        original += ["--nomodel", "--extsize", "150"]
        adapter += ["--nomodel", "true", "--extsize", "150"]
    if kind == "broad":
        original += ["--broad", "--broad-cutoff", "0.1"]
        adapter += ["--broad", "true", "--broad-cutoff", "0.1"]
    else:
        original += ["--call-summits"]
        adapter += ["--call-summits", "true"]
    if name == "se-narrow":
        original += ["-B", "--SPMR"]
        adapter += ["--bedgraph", "true", "--spmr", "true"]
    call(original, direct)
    call(adapter, run)
    results = {}
    for product, benchmark in expected.items():
        if Path(product).name != product or not product.startswith("peaks_"):
            raise ValueError("Invalid product path")
        stock = (direct / product).read_bytes()
        actual = (wrapped / product).read_bytes()
        if product.endswith(".xls"):
            # The comment header includes the run-specific source path.
            def table(raw):
                return b"\n".join(row for row in raw.splitlines() if row and not row.startswith(b"#"))
            stock = table(stock)
            actual = table(actual)
            known = benchmark["data_sha256"]
        else:
            known = benchmark["sha256"]
        if not stock or stock != actual:
            raise ValueError(f"Direct and packaged outputs differ in {name} for {product}.")
        digest = hashlib.sha256(actual).hexdigest()
        if digest != known:
            raise ValueError(f"Both runs agree but differ from the recorded reference in {name} for {product}.")
        results[product] = digest
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("jar", "executable", "inputs", "out"):
        parser.add_argument("--" + arg, required=True, type=Path)
    parser.add_argument("--version", required=True, choices=["2.2.7.1", "2.2.9.1"])
    parser.add_argument("--download", action="store_true", help="Fetch missing public benchmark files.")
    args = parser.parse_args()
    for arg in ("jar", "executable", "inputs", "out"):
        setattr(args, arg, getattr(args, arg).absolute())
    manifest = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf-8"))
    verify_inputs(args, manifest)
    args.out.mkdir(parents=True)
    comparisons = {}
    for name, fmt, kind in [("se-narrow", "BED", "narrow"), ("se-broad", "BED", "broad"),
                            ("pe-bam-narrow", "BAMPE", "narrow"), ("pe-bam-broad", "BAMPE", "broad"),
                            ("pe-bed-narrow", "BEDPE", "narrow")]:
        comparisons[name] = compare(args, name, fmt, kind, manifest["products"][name])
    summary = {"version": args.version, "jar_sha256": checksum(args.jar), "product_sha256": comparisons}
    (args.out / "comparison.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("Verified five paired direct and packaged comparisons in", args.out)


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError, urllib.error.URLError) as error:
        print("SKIP3", error, "Check inputs, access permissions and installed commands.", file=sys.stderr)
        sys.exit(3)
    except (ValueError, KeyError, OSError, subprocess.SubprocessError) as error:
        print("FAIL2", error, "Correct the problem, discard partial outputs and retry with a new --out.", file=sys.stderr)
        sys.exit(2)
