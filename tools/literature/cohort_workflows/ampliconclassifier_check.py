# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare human tumor study results with direct AmpliconClassifier 0.4.11."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import ampliconclassifier_study_breast as breast
import ampliconclassifier_study_compare as comparison
import ampliconclassifier_study_prepare as preparation

SOURCES = {
    "GLASS.tar.gz": "19905aa510945eca72314c6c6149314a48b3c91cebe0a29a6e6c7d0196d342fc",
    "R005.xlsx": "8c6a883bbeebcb9c387ef40e6f37b10aa2afe88a61ec77d5ecb857f9821585b7",
    "Fig3A.ipynb": "515bb556031d21e64a0335943344bf344000e0d7e4672769ed86480e008c10f4",
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def invoke(*command, cwd, name):
    log = cwd / (name + ".log")
    with log.open("x") as out:
        code = subprocess.run(command, cwd=cwd, stdout=out, stderr=subprocess.STDOUT, timeout=900).returncode
    if code == 3:
        raise FileNotFoundError(f"Required runtime unavailable. See {log}")
    check(code == 0, f"Comparison exited {code}. See {log}")


def preflight(args):
    check(__debug__ and sys.version_info >= (3, 11), "Use Python 3.11+ with assertions enabled")
    rt = args.runtime
    masks = rt / "data-repo/GRCh37"
    for name in ("java", "Rscript"):
        if not shutil.which(name):
            raise FileNotFoundError(f"Put {name} on PATH")
    for item in (args.jar, rt / "bin/python", rt / "amplicon_classifier.py",
                 rt / "amplicon_similarity.py", masks / "file_list.txt",
                 masks / "GRCh37_wgMapabilityExcludable.bed", masks / "conserved.gain5.bed"):
        if not item.is_file():
            raise FileNotFoundError(f"Restore {item}")
    for name, digest in SOURCES.items():
        path = args.stage / "refs" / name
        check(sha(path) == digest, f"Unexpected {name} digest. Restore the study revision")

    check(sha(rt / "amplicon_classifier.py") ==
          "22d536be87f72cca3d09e7d9b4985505696bd39a19a927a228bbd9d559d48e3f",
          "Expected the pinned 0.4.11 classification script")
    check(sha(rt / "amplicon_similarity.py") ==
          "6d774ad94fa23962423aac689456f58634602a7910e0d2c9e660f9e980704cc4",
          "Expected the pinned 0.4.11 similarity script")


def compare_entropy(args, pair):
    path = args.out / "entropy"
    path.mkdir()
    rt = args.runtime
    invoke(rt / "bin/python", HERE / "ampliconclassifier_complexity_stock.py",
           "--script", rt / "amplicon_classifier.py", "--reference", "GRCh37",
           "--manifest", args.out / "direct.tsv", "--prefix", path / "AC",
           cwd=path, name="original")
    selected = json.loads((path / "AC.selections.json").read_text())
    columns = ("total_feature_entropy", "decomp_entropy", "Amp_nseg_entropy")
    reference = {name: {"whole_amplicon": info["whole"]} for name, info in selected.items()}
    for r in comparison.table(path / "AC_feature_entropy.tsv"):
        reference[r["sample"] + "_" + r["amplicon"]][r["feature"]] = [float(r[c]) for c in columns]
    check(len(reference) == 2, "Expected two human amplicons")
    maximum = 0.
    checked = 0
    for i, (_, cycles, graph) in enumerate(pair):
        key = Path(graph).name.removesuffix("_graph.txt")
        corrected = path / "AC_annotated_cycles_files" / (key + "_annotated_cycles.txt")
        features = path / f"features-{i}.tsv"
        records = []
        for feature, roles in selected[key]["features"].items():
            for role in ("include", "exclude"):
                records.extend([feature, cycle, role] for cycle in roles[role])
            if not any(roles.values()):
                records.append([feature, ".", "empty"])
        preparation.write(features, ["feature", "cycle", "role"], records)
        bed = rt / "data-repo/GRCh37/GRCh37_wgMapabilityExcludable.bed"
        for mode, source, opt in (("raw", cycles, ["--low-complexity", bed]),
                                  ("corrected", corrected, ["--features", features])):
            label = f"{mode}-{i}"
            invoke("java", "-jar", args.jar, "ampliconclassifier", "complexity",
                   "--graph", graph, "--cycles", source, *opt, "--out", label,
                   "--no-log", "--no-config", cwd=path, name=label)
            rows = comparison.table(path / label / "complexity.tsv")
            expected = {"whole_amplicon"} if mode == "raw" else set(reference[key])
            check({r["feature"] for r in rows} == expected and len(rows) == len(expected),
                  f"Feature set changed in {label}")
            for row in rows:
                for field, value in zip(columns, reference[key][row["feature"]], strict=True):
                    diff = abs(float(row[field]) - value)
                    check(diff <= 1e-10, f"Unexpected {field} for {label}")
                    maximum = max(diff, maximum)
                    checked += 1
    return {"checked_values": checked, "maximum_absolute_difference": maximum}


def validate(args):
    stage, out, rt, jar = args.stage, args.out, args.runtime, args.jar
    preflight(args)
    out.mkdir(parents=True, exist_ok=False)
    os.environ.update(AA_DATA_REPO=str(rt / "data-repo"), MPLCONFIGDIR=str(out / "mpl"),
                      MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1")
    for folder in ("inputs", "stock"):
        shutil.copytree(stage / folder, out / folder)
    shutil.copyfile(stage / "glass.json", out / "glass.json")
    (out / "refs").mkdir()
    pair = sorted(line.split("\t") for line in (out / "stock/pair001/input.txt").read_text().splitlines()
                  if line.endswith("_amplicon1_graph.txt"))
    check(len(pair) == 2 and all(Path(p).resolve().is_relative_to(stage / "graphs")
                                for row in pair for p in row[1:]), "Unexpected GLASS control")
    preparation.write(out / "pair.tsv", ["sample", "cycles", "graph"], pair)
    (out / "direct.tsv").write_text("".join("\t".join(row) + "\n" for row in pair))
    digest = sha(jar)
    invoke(sys.executable, "-B", HERE / "ampliconclassifier_original_check.py",
           "--work", out / "paired", "--runtime", rt, "--jar", jar, "--sha256", digest,
           "--input", out / "pair.tsv", cwd=out, name="controls")
    original = json.loads((out / "paired/validation.json").read_text())
    entropy = compare_entropy(args, pair)
    comparison.validate(out, jar, rt)
    product = out / "package" / digest
    data = json.loads((product / "comparison.json").read_text())
    check(data["GLASS_original_commands"] == data["GLASS_native_commands"] == 38
          and data["GLASS_original_score_rows"] == data["GLASS_native_score_rows"] == 22,
          "GLASS scoring coverage changed")
    check(sum(int(r["pairs"]) for r in data["GLASS"]["transitions"]) == 17,
          "GLASS significant pair count changed")
    breast.check(out, jar)
    p042 = json.loads((product / "P042/comparison.json").read_text())
    result = {"jar_sha256": digest, "original": original, "entropy": entropy,
              "P011_R005": data, "P042_example": p042}
    (out / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("stage", "out", "runtime", "jar"):
        p.add_argument("--" + key, type=lambda path: Path(path).resolve(), required=True)
    args = p.parse_args()
    try:
        validate(args)
    except FileNotFoundError as exc:
        print(f"SKIP3. {exc}. Restore the stage or runtime, then retry with a fresh --out.", file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"FAIL2. {type(exc).__name__} {exc}. Check the study sources, logs and runtime version.",
              file=sys.stderr)
        return 2
    print(f"PASS. See {args.out / 'comparison.json'} for checks and scope.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
