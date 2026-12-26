#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline catalog release check. No study data or analysis runtimes are needed."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile


ROOT = Path(__file__).resolve().parents[2]
PREFIX = "https://github.com/robbyjo/OmicsMatic/blob/main/"
CURRENT = "20261226-r2"
EDITIONS = [CURRENT, "20261226", "20261225-r16", "20261225-r15", "20261225-r14", "20261225-r13", "20261225-r12", "20261225-r11", "20261225-r10", "20261225-r9", "20261225-r8", "20261225-r7", "20261225-r6", "20261225-r5", "20261225-r4", "20261225-r3", "20261225-r2", "20261225", "20261224-r2", "20261224", "20261223", "20261221", "20261220", "20261215"]
# Expected primary ID, command and matching Java test source, independent of the JAR.
ROUTES = {
    "cojo": ("gcta", "gcta-tools", "GctaCojoCliTest"),
    "fastgwa": ("gcta", "gcta-tools", "GctaQuantitativeTest"),
    "review-fastgwa-glmm": ("gcta", "gcta-tools", "GctaWorkflowCliTest"),
    "review-gcta-greml": ("gcta", "gcta-tools", "GctaRemlSummaryAuditTest"),
    "skato": ("skat", "skat-tools", "SkatWorkflowCliTest"),
    "review-ld-score-regression-method": ("ldsc", "ldsc-tools", "LdscCalibrationTest"),
    "review-ldscore": ("ldstore", "ldstore-tools", "QctoolCliTest"),
    "review-ldpred2-auto": ("ldpred", "ldpred2-tools", "LdPred2WorkflowCliTest"),
    "predixcan": ("metaxcan", "metaxcan-tools", "MetaxcanWorkflowTest"),
    "multixcan": ("metaxcan", "metaxcan-tools", "MetaxcanKeyWorkflowTest"),
    "review-pc-air": ("genesis", "genesis-tools", "PcairNativeTest"),
    "review-pc-relate": ("genesis", "genesis-tools", "GenesisRequestTest"),
    "review-minimac3": ("minimac", "minimac-tools", "MinimacWorkflowTest"),
    "review-storey-method": ("review-qvalue", "qvalue", "QvalueNativeTest"),
    "review-genomestudio-plink-input-report": ("review-genomestudio", "genomestudio", "GenomeStudioReportTest"),
    "voom": ("limma", "limma-tools", "LimmaVoomTest"),
    "popscle": ("demuxlet", "popscle", "PopscleCliTest"),
    "subread-suite": ("featurecounts", "feature-counts", "FeatureCountsCliTest"),
    "review-harmonypy": ("harmony", "cell-embed", "HarmonyJavaCliTest"),
    "review-scanvi": ("scvi", "scvi-tools", "ScviToolsCliTest"),
    "review-arboreto": ("review-grnboost2", "grnboost2", "GrnBoost2CliTest"),
    "review-cytotrace": ("review-cellrank", "cellrank", "CellrankCliTest"),
    "hmmratac": ("macs", "macs3", "Macs3HmmratacTest"),
}


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(java, jar, work, name, *args):
    folder = work / name
    command = [java, "-jar", jar, "omics-catalog", "search", *args, "--no-config", "--no-log", "--out", folder]
    result = subprocess.run(command, cwd=work, capture_output=True, timeout=240)
    check(result.returncode == 0, f"{name} failed: {result.stderr[-800:]!r}")
    return folder


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "work", "out"):
        parser.add_argument("--" + flag, required=True, type=Path)
    args = parser.parse_args()
    java, jar = args.java.resolve(strict=True), args.jar.resolve(strict=True)
    work = args.work.resolve()
    check(not args.out.exists(), "Choose a fresh JSON output")
    work.mkdir()
    original = digest(jar)
    report = {"snapshots": {}, "families": {}, "routes": {}}
    with zipfile.ZipFile(jar) as z:
        classes = set(z.namelist())
    for edition in EDITIONS:
        base = ROOT / "docs/literature" / ("catalog-" + edition)
        folder = run(java, jar, work, edition, "--snapshot", edition)
        source = table(base / "tool-uses.tsv")
        observed = table(folder / "observations.tsv")
        links = table(folder / "families.tsv")
        check(len(source) == len(observed) and len(source) > 0, f"{edition} row count")
        for i, (old, new) in enumerate(zip(source, observed), 1):
            check(new["observation_row"] == str(i) and all(new[k] == val for k, val in old.items()),
                  f"{edition} changed observation {i}")
        expected = [x for x in observed if x["project_status"] == "validated-family-alias"
                    and x["source_publication"] != "pending publication" and x["tool_id"] in ROUTES]
        check(len(expected) == len(links), f"{edition} route count")
        for x, row in zip(expected, links):
            check(all(x[k] == row[k] for k in ("paper_id", "tool_id", "observation_row")), "Misaligned alias")
            key = row["tool_id"]
            family, command, test = ROUTES[key]
            check(row["family_id"] == family and row["command_hint"].split()[0] == command, key)
            check(row["scope_limits"] and (ROOT / row["guide"]).is_file(), f"{key} missing guide or scope")
            check((ROOT / "src/test/java/org/jlinalg/cli" / (test + ".java")).is_file(), test)
        report["snapshots"][edition] = {"observations": len(observed), "linked": len(links)}
        if edition == CURRENT:
            current = folder
            labels = {r["tool_id"]: r for r in table(base / "implementation-status.tsv")}
            check(set(ROUTES) == {s for s, r in labels.items() if r["project_status"] == "validated-family-alias"},
                  "Update route coverage for the current catalog")
            skipped = table(folder / "skipped.tsv")
            held = {r["tool_id"] for r in skipped}
            check(len(skipped) == 18 and "review-longread-umi" in held
                  and not held.intersection({"review-medaka", "review-rerio"}),
                  "Changed skip coverage")
            check(len(links) == 85 and len({r["paper_id"] for r in links}) == 54, "Changed link coverage")
            for row in links:
                key, parent = row["tool_id"], row["family_id"]
                url = row["public_source_url"]
                check(url.startswith(PREFIX) and url == labels[parent]["public_source_url"], key + " source")
                relative = url.removeprefix(PREFIX)
                check((ROOT / relative).is_file(), relative)
                check(relative.removeprefix("src/main/java/").removesuffix(".java") + ".class" in classes,
                      "Missing implementation " + relative)
                report["routes"][key] = {"family": parent, "source": relative, "guide": row["guide"],
                                         "test": ROUTES[key][2], "observations": int(labels[key]["observations"])}
    uses = table(current / "observations.tsv")
    for parent in sorted({p for p, _, _ in ROUTES.values()}):
        group = sorted(k for k, (p, _, _) in ROUTES.items() if p == parent)
        labels = {parent, *group}
        wanted = [r for r in uses if r["tool_id"] in labels]
        for label in [parent, *group]:
            folder = run(java, jar, work, "filter-" + label, "--family", label.upper())
            check(table(folder / "observations.tsv") == wanted, f"Incomplete family {label}")
            check({r["tool_id"] for r in table(folder / "families.tsv")} == set(group), label)
        report["families"][parent] = {"aliases": group, "papers": len({r["paper_id"] for r in wanted}),
                                      "observations": len(wanted)}
    check(digest(jar) == original, "JAR changed")
    report.update(status="PASS", alias_observations=85, alias_papers=54, skipped_labels=len(skipped),
                  filter_searches=len(ROUTES)+len(report["families"]))
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
