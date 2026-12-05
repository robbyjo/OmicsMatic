"""Compare every output byte with the original msigdbr 7.5.1 human membership table."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

CASES = {
    "H": ["--category", "H"], "C8": ["--category", "C8"],
    "C2": ["--category", "C2"], "C5": ["--category", "C5"],
    "full_bp": ["--category", "C5", "--subcategory", "GO:BP"],
    "short_bp": ["--category", "C5", "--subcategory", "BP"],
    "across_bp": ["--subcategory", "BP"], "all": [],
    "bad_category": ["--category", "h"],
    "bad_subcategory": ["--category", "H", "--subcategory", "BP"],
}


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare(original, actual):
    digest = hashlib.sha256()
    size = lines = 0
    with gzip.open(original, "rb") as lhs, actual.open("rb") as rhs:
        for expected in iter(lambda: lhs.read(1024 * 1024), b""):
            observed = rhs.read(len(expected))
            if expected != observed:
                offset = next((i for i, pair in enumerate(zip(expected, observed))
                               if pair[0] != pair[1]), len(observed))
                raise ValueError(f"{original.name} first differs at byte {size + offset}")
            digest.update(expected)
            size += len(expected)
            lines += expected.count(b"\n")
        if rhs.read(1):
            raise ValueError(f"{actual.name} contains extra bytes")
    return {"rows": lines - 1, "columns": 15, "bytes": size, "sha256": digest.hexdigest(),
            "all_bytes_match": True}


def validate(jar, bundle, original, out, heap):
    out.mkdir(mode=0o700)
    receipt = {"package": "msigdbr", "release": "7.5.1", "species": "Homo sapiens",
               "jar_sha256": sha256(jar), "sort_locale": "C", "cases": {}}
    for name, options in CASES.items():
        print(f"Checking {name}", flush=True)
        tsv = out / f"{name}.tsv"
        result = subprocess.run(["java", f"-Xmx{heap}", "-jar", str(jar), "msigdbr",
                                 "--bundle", str(bundle), *options, "--out", str(tsv)],
                                capture_output=True, text=True)
        (out / f"{name}.log").write_text(result.stdout + result.stderr, encoding="utf-8")
        if name.startswith("bad_"):
            error = (original / f"{name}.error").read_text(encoding="utf-8").strip()
            if result.returncode != 2 or tsv.exists() or error not in (result.stdout + result.stderr).lower():
                raise ValueError(f"{name}: expected both implementations to reject the input with '{error}'")
            check = {"original_error": error, "native_exit": result.returncode, "result_absent": True}
        else:
            if result.returncode:
                raise RuntimeError(f"{name}: native exit {result.returncode}. See {name}.log")
            check = compare(original / f"{name}.tsv.gz", tsv)
        receipt["cases"][name] = check
        print(name, check, flush=True)
    equal = [receipt["cases"][case]["sha256"] for case in ("short_bp", "full_bp", "across_bp")]
    if len(set(equal)) != 1:
        raise ValueError("The three original biological process selections differ.")
    (out / "comparison.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "bundle", "original", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--heap", default="4g")
    validate(**vars(parser.parse_args()))
