"""Compare the installed 0.4.11 source and packaged Java entry points on one tumour pair."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(command, cwd, env, expected=0):
    result = subprocess.run(command, cwd=cwd, env=env, capture_output=True, text=True)
    if result.returncode != expected:
        raise RuntimeError(f"Expected {expected}, got {result.returncode}: {result.stdout[-900:]} {result.stderr[-900:]}")


def rows(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("jar", "runtime", "input", "work"):
        parser.add_argument("--" + flag, required=True, type=Path)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--ref", choices=["GRCh37", "hg19", "GRCh38"], default="GRCh37")
    args = parser.parse_args()
    jar, runtime, source, work = (p.resolve() for p in (args.jar, args.runtime, args.input, args.work))
    if digest(jar) != args.sha256:
        raise ValueError("Unexpected JAR digest")
    work.mkdir()
    submitted = rows(source)
    if len(submitted) != 2:
        raise ValueError("Supply exactly two manifest rows")
    env = dict(os.environ, AA_DATA_REPO=str(runtime / "data-repo"), MPLCONFIGDIR=str(work / "mpl"),
               PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    data = work / "inputs"
    data.mkdir()
    for i, row in enumerate(submitted):
        for key in ("cycles", "graph"):
            src = (source.parent / row[key]).resolve()
            local = data / src.name
            if local.exists():
                raise ValueError("The comparison requires distinct original filenames")
            local.symlink_to(src)
            row[key] = src.name
    single, pair = data / "single.tsv", data / "pair.tsv"
    for path, subset in [(single, submitted[:1]), (pair, submitted)]:
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["sample", "cycles", "graph"], delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(subset)
    dup = data / "duplicate.tsv"
    dup.write_text(single.read_text() + single.read_text().splitlines()[1] + "\n")
    metrics = {}
    for name, op, entries, extra in [
        ("similarity", "similarity", pair, []),
        ("unfiltered", "similarity", pair, ["--no-lc-filter", "true"]),
        ("single", "similarity", single, []),
        ("classification", "classify", pair, []),
        ("classification_minimal", "classify", single, ["--report-complexity", "false", "--verbose-classification", "false"])
    ]:
        case = work / name
        case.mkdir()
        direct = case / "direct"
        direct.mkdir()
        output = case / "packaged"
        stock_script = runtime / ("amplicon_classifier.py" if op == "classify" else "amplicon_similarity.py")
        direct_list = case / "direct-input.tsv"
        direct_list.write_text("\n".join(entries.read_text().splitlines()[1:]) + "\n")
        shift = ["--no_LC_filter"] if name == "unfiltered" else []
        if name == "classification":
            shift = ["--report_complexity", "--verbose_classification"]
        run([runtime / "bin/python", stock_script, "-i", direct_list, "-o", direct / "AC", "--ref", args.ref, *shift], data, env)
        common = ["java", "-jar", jar, "ampliconclassifier", op + "-original", "--ref", args.ref,
                  "--script", stock_script, "--data-repo", runtime / "data-repo", "--python", runtime / "bin/python",
                  "--no-config", "--no-log"]
        run([*common, "--input", entries, "--out", output, *extra], data, env)
        saved = output / "stock"
        originals = sorted(x.relative_to(direct) for x in direct.rglob("*") if x.is_file())
        assert originals == sorted(x.relative_to(saved) for x in saved.rglob("*") if x.is_file())
        identical, same_rows = [], []
        for p in originals:
            if p.name == "AC_features_to_graph.txt":
                direct_lines = (direct / p).read_text().splitlines()
                stock_lines = (saved / p).read_text().splitlines()
                normalize = lambda lines: sorted(tuple(Path(c).name for c in line.split("\t")) for line in lines)
                assert normalize(direct_lines) == normalize(stock_lines)
                continue
            if (direct / p).read_bytes() == (saved / p).read_bytes():
                identical.append(p.name)
            else:
                assert sorted((direct / p).read_text().splitlines()) == sorted((saved / p).read_text().splitlines()), p
                same_rows.append(p.name)
        case_summary = {"stock_outputs": len(originals), "byte_identical": len(identical), "row_order_only": same_rows}
        if op == "similarity":
            scores = rows(saved / "AC_amplicon_similarity_scores.tsv")
            case_summary.update(returned_pairs=len(scores), numeric_columns=17)
            if scores:
                case_summary["similarity_score"] = float(scores[0]["SimilarityScore"])
                case_summary["similarity_p"] = float(scores[0]["SimScorePvalue"])
            else:
                assert "No eligible pair" in (output / "WARNINGS.md").read_text()
        else:
            profiles = rows(saved / "AC_amplicon_classification_profiles.tsv")
            case_summary["classified"] = len(profiles)
            case_summary["classes"] = [r["amplicon_decomposition_class"] for r in profiles]
            if name == "classification":
                case_summary["total_feature_entropies"] = [float(r["total_feature_entropy"]) for r in rows(saved / "AC_feature_entropy.tsv")]
            for mapping in rows(output / "feature-graphs.tsv"):
                assert (output / mapping["intervals"]).is_file()
                key = mapping["sample"] + "_" + mapping["amplicon"]
                assert Path(mapping["graph"]).name == key + "_graph.txt"
        metrics[name] = case_summary
    diagnostics = {}
    for case, opts, code, phrase in [
        ("missing_release", ["--script", work / "missing/amplicon_similarity.py"], 3, "Restore"),
        ("missing_reference", ["--data-repo", work / "missing-ref"], 3, "Restore"),
        ("missing_python", ["--python", work / "missing/python"], 3, "Cannot start"),
        ("unsupported_version", ["--expected-version", "0.4.12"], 2, "exact upstream 0.4.11"),
        ("duplicate_id", ["--input", dup], 2, "Duplicate"),
        ("invalid_cn", ["--min-cn", "-1"], 2, "Invalid --min-cn")
    ]:
        options = {"--input": pair, "--script": runtime / "amplicon_similarity.py", "--ref": args.ref,
                   "--data-repo": runtime / "data-repo", "--python": runtime / "bin/python"}
        options[opts[0]] = opts[1]
        output = work / case
        cmd = ["java", "-jar", jar, "ampliconclassifier", "similarity-original", "--no-config", "--no-log", "--out", output]
        run(cmd + [item for kv in options.items() for item in kv], data, env, code)
        status = json.loads((output / "analysis-status.json").read_text())
        assert status["exit_code"] == code and phrase in (output / "WARNINGS.md").read_text()
        assert not (output / "stock").exists()
        diagnostics[case] = status
    result = {"jar_sha256": digest(jar), "upstream": "0.4.11", "assembly": args.ref,
              "submitted_amplicons": 2, "paired_comparisons": metrics, "diagnostics": diagnostics}
    (work / "validation.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
