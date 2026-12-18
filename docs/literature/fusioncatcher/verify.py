# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify four native human report operations against FusionCatcher 0.99.7c."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

PINS = Path(__file__).with_name("sources.json")
FINAL = "final-list_candidate-fusion-genes.txt"
SUMMARY = "summary_candidate_fusions.txt"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def inputs(folder, manifest):
    result = {}
    for key, pin in manifest["files"].items():
        path = folder / key
        result[key] = sha(path)
        require(
            result[key] == pin["sha256"] and path.stat().st_size == pin["bytes"],
            "Check size and SHA-256 of " + key,
        )
    return result


# Synthetic candidate evidence. Placeholder strings occupy the sequence fields.
def gen(header):
    def tab(lines):
        return ("\n".join("\t".join(map(str, fields)) for fields in lines) + "\n").encode()

    h = header.split("\t")[:15]
    assert len(h) == 15
    bow = [h[i] for i in [0, 1, 10, 11, 12, 13, 8, 9, 4, 5, 6, 7, 14]]
    candidates = [
        [
            "Fusion_gene_1",
            "Fusion_gene_2",
            "Count_paired-end_reads",
            "Fusion_gene_symbol_1",
            "Fusion_gene_symbol_2",
            "Information_fusion_genes",
            "Analysis_status",
        ]
    ]
    candidates += [
        ["id0", "bb0", 2, "A", "B", "old", "further_analysis"],
        [
            "bb0",
            "id0",
            7,
            "B",
            "A",
            "short_distance,dist200kbp,dist100kbp,dist10kbp,dist1000bp,known",
            "FURTHER_ANALYSIS",
        ],
    ]
    psl = [
        [
            "gene-5end",
            "gene-5end_symbol",
            "chromosome_gene-5end",
            "strand_gene-5end",
            "end_chromosome_part-1-read-mapped-gene-5end",
            "gene-3end",
            "gene-3end_symbol",
            "chromosome_gene-3end",
            "strand_gene-3end",
            "start_chromosome_part-2-of-read-mapped-gene-3end",
            "counts",
            "longest_anchor",
            "fusion_sequence",
        ]
    ]
    bt = [bow]
    amb = []
    for i in range(180):
        a = "id" + str(i)
        b = "bb" + str(i)
        x = "igh_LOCUS" if i % 7 == 0 else "L" + str(i % 11)
        y = "R" + str(i % 13)
        t = i * 200 + 124
        r = i % 4
        n = i % 5
        anchor = [5, 39, 40, 41, 75][i % 5]
        if i:
            labels = [
                "",
                "short_distance",
                "foo,dist45",
                "dist200kbp,dist100kbp",
                "dist200kbp,dist100kbp,dist10kbp",
                "dist200kbp",
                "readthrough",
                "tcga,healthy",
            ][i % 8]
            candidates.append([a, b, n, x, y, labels, "further_analysis"])
        candidates.append([a, b, 999, x, y, "ignored", "skipped"])
        psl.append([a, x, 1, "1", t, b, y, 2, "-1", t + 90, r, anchor, "."])
        if i % 3 != 2:
            row = [
                x,
                y,
                a,
                b,
                "",
                "",
                "1:" + str(t) + ":+",
                "2:" + str(t + 90) + ":-",
                n + 2,
                r + 1,
                anchor,
                "BOWTIE",
                ".",
            ]
            bt.append(row)
            if i % 4 == 0:
                for j in [1, 2]:
                    bt.append(
                        row[:4] + ["X" + str(j), "Y" + str(j)] + row[6:11] + ["BOWTIE" + str(j), "."]
                    )
        if i % 2 == 0:
            amb.extend([[a, b, 66], [b, a, 3]])
    return {
        "bowtie.tsv": tab(bt),
        "candidates.tsv": tab(candidates),
        "ambiguous.tsv": tab(amb),
        "support.tsv": tab(psl),
    }


methods = ["blat", "star", "bowtie2", "bwa", "spotlight"]


def merge_args(name):
    opts = ["--input_bowtie", "bowtie.tsv", "--input_candidate_fusion_genes", "candidates.tsv"]
    if name != "base":
        opts += ["--input_ambiguous", "ambiguous.tsv"]
        for k in methods:
            opts += ["--input_" + k, "support.tsv"]
    if name == "tuned":
        opts += [
            "--anchor2",
            "44",
            "--supporting_reads_star",
            "0",
            "--supporting_pairs_blat",
            "3",
            "--supporting_reads_bowtie2",
            "4",
            "--supporting_pairs_spotlight",
            "1",
            "--supporting_reads_bwa",
            "3",
        ]
    if name != "long":
        opts += ["--squish-report"]
    return opts


def verify(args):
    require(not args.out.exists() and not args.out.is_symlink(), "Choose a new verification file")
    args.jar = args.jar.resolve(strict=True)
    args.inputs = args.inputs.resolve(strict=True)
    if Path(args.java).is_file():
        args.java = Path(args.java).resolve(strict=True)
    manifest = json.loads(PINS.read_text(encoding="utf-8"))
    pinned = inputs(args.inputs, manifest)
    report = dict(
        jar_sha256=sha(args.jar),
        sources_sha256=sha(PINS),
        verifier_sha256=sha(Path(__file__)),
        controls=pinned,
        checks={},
        metrics={},
        scope="Human FusionCatcher 0.99.7c candidate reports only. No raw calls or participant-level reproduction.",
    )
    with TemporaryDirectory() as scratch:
        root = Path(scratch)
        for key in pinned:
            (root / key).write_bytes((args.inputs / key).read_bytes())
        header = (root / "release.tsv").read_text(encoding="utf-8").splitlines()[0]
        for name, data in gen(header).items():
            (root / name).write_bytes(data)
            require(
                sha(root / name) == manifest["synthetic_inputs"][name],
                "Synthetic input drift in " + name,
            )

        def invoke(name, command):
            path = root / name
            r = subprocess.run(
                [args.java, "-jar", args.jar, *command, "--out", path],
                cwd=root,
                capture_output=True,
                timeout=180,
            )
            if r.returncode == 3:
                raise FileNotFoundError("Missing runtime or control for " + name)
            require(r.returncode == 0, "Check the JAR and inputs for " + name)
            status = json.loads((path / "analysis-status.json").read_text(encoding="utf-8"))
            require(
                status["exit_code"] == 0
                and status["status"] in ("completed", "completed-with-warnings"),
                "Unexpected status " + name,
            )
            require((path / "WARNINGS.md").stat().st_size > 0, "Missing warnings for " + name)
            return path

        def check(key, path):
            observed = sha(path)
            require(observed == manifest["outputs"][key], "Original output mismatch for " + key)
            report["checks"][key] = observed

        def totals(path):
            return {r["metric"]: int(r["value"]) for r in table(path / "summary.tsv")}

        for label, num, kept, pairs in [
            ("early", 25, 20, 17),
            ("release", 20, 20, 17),
            ("ensemble", 355, 355, 150),
        ]:
            expected = [] if label == "ensemble" else ["--expected-summary", "original-summary.txt"]
            plain = invoke(label, ["fusioncatcher", "summarize", "--input", label + ".tsv", *expected])
            filtered = invoke(
                label + "-filter", ["fusioncatcher", "filter", "--input", label + ".tsv", *expected]
            )
            check(label + ".summary", plain / SUMMARY)
            check(label + ".after", filtered / SUMMARY)
            check(label + ".filtered", filtered / FINAL)
            require(
                sha(plain / FINAL) == pinned[label + ".tsv"],
                "Unexpected rewrite while summarizing " + label,
            )
            if label != "ensemble":
                require(sha(filtered / FINAL) == pinned["release.tsv"], "Archived list mismatch")
                diff = [{"line": "23", "difference": "CHANGED"}]
                require(
                    table(filtered / "summary-differences.tsv") == diff
                    and "Summary mismatch" in (filtered / "WARNINGS.md").read_text(encoding="utf-8"),
                    "Expected discrepancy after filtering",
                )
                require(
                    table(plain / "summary-differences.tsv") == ([] if label == "early" else diff),
                    "Expected historical summary comparison",
                )
                require(
                    (sha(plain / SUMMARY) == pinned["original-summary.txt"]) == (label == "early"),
                    "Wrong archived summary revision",
                )
            metrics = totals(plain)
            after = totals(filtered)
            require(
                (metrics["input_rows"], metrics["pairs"], metrics["transcripts"]) == (num, pairs, num),
                "Input summary for " + label,
            )
            require(
                (after["output_rows"], after["pairs"], after["transcripts"], after["suppressed"])
                == (kept, pairs, kept, num - kept),
                "Filtered summary for " + label,
            )
            groups = table(plain / "pairs.tsv")
            require(
                len(groups) == pairs and sum(int(x["rows"]) for x in groups) == num,
                "Pair audit for " + label,
            )
            for name, want in zip(
                ["reciprocal", "known", "questionable", "readthrough"],
                [38, 62, 41, 28] if label == "ensemble" else [0, 17, 0, 0],
            ):
                require(
                    sum(x[name] == "true" for x in groups) == metrics[name] == want,
                    "Flag " + name + " for " + label,
                )
            audit = table(filtered / "decisions.tsv")
            require(
                len(audit) == num and [int(a["row"]) for a in audit] == list(range(1, num + 1)),
                "Decision rows for " + label,
            )
            kept_rows = set()
            for i, row in enumerate(audit, 1):
                if row["decision"] == "KEEP":
                    kept_rows.add(i)
                    require(
                        int(row["output_row"]) == len(kept_rows) and not row["suppressed_by"],
                        "Retained row " + str(i),
                    )
                else:
                    require(
                        row["decision"] == "SUPPRESS"
                        and int(row["suppressed_by"]) in kept_rows
                        and not row["output_row"],
                        "Invalid suppressor at " + str(i),
                    )
            require(len(kept_rows) == kept, "Wrong filter audit count")
            report["metrics"][label] = dict(as_supplied=metrics, filtered=after)
        for tag, n in [("base", 120), ("long", 720), ("squish", 156), ("tuned", 162)]:
            original = merge_args(tag)
            argv = ["fusioncatcher", "merge"]
            if "--squish-report" in original:
                original.remove("--squish-report")
            else:
                argv.append("--long-report")
            for token in original:
                argv.append(
                    token.replace("--input_candidate_fusion_genes", "--candidates")
                    .replace("--input_", "--")
                    .replace("_", "-")
                )
            merged = invoke(tag, argv)
            check(tag + ".merged", merged / "merged.tsv")
            metrics = totals(merged)
            require(
                len(table(merged / "merged.tsv")) == metrics["output_rows"] == n,
                "Wrong merge size " + tag,
            )
            require(
                len(table(merged / "decisions.tsv"))
                == metrics["input_rows"]
                == (180 if tag == "base" else 1080),
                "Incomplete merge audit",
            )
            report["metrics"][tag] = metrics
        reduced = invoke("again", ["fusioncatcher", "squish", "--input", "long/merged.tsv"])
        require(
            sha(reduced / "merged.tsv") == manifest["outputs"]["squish.merged"],
            "Long report and direct squish disagree",
        )
        report["repeated_squish_sha256"] = sha(reduced / "merged.tsv")
        (root / "reports.tsv").write_text(
            "caller\tfile\nFusionCatcher\tensemble-filter/" + FINAL + "\n", encoding="utf-8"
        )
        combined = invoke("combine", ["fusion-reports", "combine", "--input", "reports.tsv"])
        ranks = table(combined / "ranks.tsv")
        votes = table(combined / "evidence.tsv")
        require(len(ranks) == 355 and len(votes) == 150, "EnFusion vote counts")
        reference = table(root / "ensemble.tsv")
        expected = sorted(range(355), key=lambda i: -int(reference[i]["Spanning_pairs"]))
        require([int(r["row"]) for r in ranks] == [i + 1 for i in expected], "EnFusion rank order")
        report["combined"] = dict(rows=len(ranks), votes=len(votes))
    require(report["checks"] == manifest["outputs"], "Missing original comparison")
    require(
        inputs(args.inputs, manifest) == pinned
        and report["jar_sha256"] == sha(args.jar)
        and report["sources_sha256"] == sha(PINS)
        and report["verifier_sha256"] == sha(Path(__file__)),
        "Input changed during verification",
    )
    report["status"] = "PASS"
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ["inputs", "out", "jar"]:
        parser.add_argument("--" + key, type=Path, required=True)
    try:
        verify(parser.parse_args())
    except (FileNotFoundError, PermissionError) as exc:
        print(
            "SKIP3. Restore readable controls, Java and the JAR, check output permissions, or skip.",
            exc,
            file=sys.stderr,
        )
        sys.exit(3)
    except (
        ValueError,
        KeyError,
        IndexError,
        TypeError,
        OSError,
        csv.Error,
        subprocess.TimeoutExpired,
    ) as exc:
        print("FAIL2. Check versions, files and the new output path.", exc, file=sys.stderr)
        sys.exit(2)
