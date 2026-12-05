"""Run the packaged Louvain adapter and compare its complete outputs with original R."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def verify(jar, library, controls, out):
    out.mkdir(mode=0o700)
    with jar.open("rb") as src:
        digest = hashlib.file_digest(src, "sha256").hexdigest()
    results = []
    for case, weights, seed, resolutions in (
        ("karate", "auto", 2026, "0.5,1,2"), ("weighted_auto", "auto", 61, "1,0.5,1"),
        ("weighted_none", "none", 61, "1,0.5,1"), ("weighted_jaccard", "jaccard", 61, "1,0.5,1"),
        ("isolates", "none", 7, "1"), ("negative", "auto", 7, "1"), ("missing_library", "auto", 7, "1"),
    ):
        inputs = controls / ("karate" if case == "missing_library" else case)
        run = out / case
        lib = out / "absent-igraph-library" if case == "missing_library" else library
        argv = ["java", "-jar", str(jar), "igraph", "louvain", "--rscript", "Rscript", "--library", str(lib),
                "--edges", str(inputs / "edges.tsv"), "--vertices", str(inputs / "vertices.tsv"), "--weights", weights,
                "--seed", str(seed), "--resolutions", resolutions, "--out", str(run)]
        call = subprocess.run(argv, capture_output=True, text=True)
        if case in ("negative", "missing_library"):
            expected = 3 if case == "missing_library" else 2
            if call.returncode != expected or (run / "results").exists() or not (run / "WARNINGS.md").is_file():
                raise ValueError(f"{case}: unexpected error handling: {call.stderr}")
            results.append({"case": case, "exit": expected, "warnings_present": True, "result_absent": True})
        else:
            if call.returncode:
                raise ValueError(f"{case}: {call.stderr}")
            counts = {}
            for name in ("membership", "summary"):
                expected = (inputs / (name + ".tsv")).read_bytes()
                actual = (run / "results" / (name + ".tsv")).read_bytes()
                if actual != expected:
                    raise ValueError(f"{case}/{name}: packaged and original R outputs differ")
                counts[name + "_rows"] = expected.count(b"\n") - 1
            results.append({"case": case, "exit": 0, "all_original_bytes_identical": True, **counts})
    receipt = {"source_version": "2.1.1", "source_archive_sha256": "c4831c306e80c28b5851d8d4bc5b1827f04cea8b9d628e1b747d2783bc65d2d3",
               "jar_sha256": digest, "cases": results}
    (out / "controls.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "library", "controls", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    verify(**{k: v.resolve() for k, v in vars(p.parse_args()).items()})
