"""Read the pinned aggregate evidence for the R048/R049 profile comparisons."""
from collections import Counter
import gzip
import math
from pathlib import Path
import xml.etree.ElementTree as ET

import openpyxl


# Table S1 cites publications for these three tests, not specific scoring files.
BENCHMARKS = {
    "ASATadjBMI": ("PGS002811", "PGP000391", "ASATadjbmi3_weights_select"),
    "T1D": ("PGS000833", "PGP000211", "T1D"),
    "T2D": ("PGS000864", "PGP000211", "T2D-gPRS"),
}


def check(ok, label):
    if not ok:
        raise ValueError("Check pinned study evidence: " + label)


def article(refs, study, doi):
    root = ET.parse(refs / (study + ".xml")).getroot()
    check(doi in [e.text for e in root.iter("article-id")], study + " article DOI")
    return [" ".join("".join(p.itertext()).split()) for p in root.iter("p")]


def scripts(refs):
    commands = [
        ("shaPRS_crossAncestry_v4.sh", 1182, "_no_dupes sum", [1, 2, 3]),
        ("shaPRS_revisionAFR_AJHG.sh", 1062, "_EUR_PRSCSx_no_dupes 2 4 6 sum", [2, 4, 6]),
        ("shaPRS_revisionAFR_AJHG.sh", 1271, "_AFR_AFR_PRSCS_no_dupes 2 4 6 sum", [2, 4, 6]),
    ]
    records = []
    for name, line, flags, columns in commands:
        lines = (refs / name).read_text(encoding="utf-8").splitlines()
        command = lines[line - 1]
        check(all(flag in command for flag in ("--bfile ", "--allow-no-sex ", "--score ",
                                                flags + " --out ")) and
              lines[line].strip() == "$plink $arguments", f"{name} line {line}")
        records.append(dict(script=name, line=line, columns=columns, mode="sum"))
    name = "IBD_reNewWave_pub_AJHG.sh"
    lines = (refs / name).read_text(encoding="utf-8").splitlines()
    check(lines[1135] == "scoreText='2 4 6'" and lines[1139] == "scoreText=''" and
          "--score " in lines[1141] and "$scoreText" in lines[1141] and
          "ignore-dup-ids cols=-scoreavgs,+scoresums" in lines[1141] and
          lines[1143].strip() == "$plink2 $arguments", name)
    return dict(sum_examples=records, separate_plink2_ibd=dict(
        script=name, line=1142, flags="ignore-dup-ids cols=-scoreavgs,+scoresums"))


def benchmark(refs, trait, link, doi, original):
    score, publication, name = BENCHMARKS[trait]
    meta = {}
    with gzip.open(refs / (score + ".txt.gz"), "rt", encoding="utf-8") as src:
        for line in src:
            if not line.startswith("#"):
                break
            if "=" in line:
                k, v = line.rstrip().split("=", 1)
                meta[k.lstrip("#")] = v
    check(link == f"https://www.pgscatalog.org/publication/{publication}/" and
          meta["pgs_id"] == score and meta["pgp_id"] == publication and
          meta["pgs_name"] == name and int(meta["variants_number"]) == original and
          meta["genome_build"] == "GRCh37" and
          meta["citation"].endswith("doi:" + doi.removeprefix("https://doi.org/")), score)
    return score


def inventory(refs):
    book = openpyxl.load_workbook(refs / "mmc2.xlsx", read_only=True, data_only=True)
    try:
        s1, s2 = (list(book[tab].values) for tab in ("TableS1", "TableS2"))
    finally:
        book.close()
    check(len(s1) == 15 and s1[1][1] == "Polygenic score abbreviation" and
          s1[1][6:8] == ("Number of variants in dataset", "Number of variants in TwinsUK"), "Table S1")
    check(len(s2) == 16 and s2[1][:6] == ("Polygenic score", "Corresponding trait", "N", "Beta", "SE", "P"),
          "Table S2")
    counts = Counter(row[0] for row in s2[2:])
    labels = {row[1] for row in s1[2:]}
    check(len(labels) == 13 and counts == Counter(labels) + Counter({"PGS CAD": 1}),
          "S1–S2 mapping, including two CAD outcomes")
    for row in s2[2:]:
        check(row[1] and 0 < row[2] <= 6847 and all(math.isfinite(x) for x in row[3:6])
              and row[4] > 0 and 0 <= row[5] <= 1, "S2 association " + row[0])
    scores = []
    for index, row in enumerate(s1[2:], 3):
        label, link, doi, original, retained = row[1], *row[4:8]
        check(label.startswith("PGS ") and 0 < retained <= original, label)
        trait = label.removeprefix("PGS ")
        match = benchmark(refs, trait, link, doi, original) if trait in BENCHMARKS else None
        scores.append(dict(row=index, trait=trait, source=link, doi=doi, original_variants=original,
                           twinsuk_variants=retained, associations=counts[label], benchmark_pgs=match))
    check({s["trait"] for s in scores if s["benchmark_pgs"]} == BENCHMARKS.keys(), "benchmark roles")
    return scores


def audit(refs: Path) -> dict:
    """Verify the staged article, table, script and score metadata after caller hash checks."""
    first = article(refs, "R048", "10.1016/j.ajhg.2024.04.009")
    check(any(all(x in p for x in ("856,877", "PRS-CS", "test set", "--score")) for p in first)
          and any("PRS profiles were generated in PLINK" in p and "UKBB" in p for p in first),
          "R048 IBD and cross-ancestry methods")
    second = article(refs, "R049", "10.1016/j.ajhg.2025.12.008")
    check(any(all(x in p for x in ("13 common metabolic traits", "6,847 participants", "PLINK 1.9",
                                   "--score", "533 twins")) for p in second), "R049 scoring cohort")
    scores = inventory(refs)
    return dict(R048=dict(ibd_snps=856877, **scripts(refs)),
                R049=dict(scored=6847, downstream=533, software="PLINK 1.9 --score",
                          scores=len(scores), aggregate_associations=sum(s["associations"] for s in scores),
                          scope="Benchmark files match the cited publications, traits and variant counts. "
                                "Exact TwinsUK weights, scoring modifiers and participant profiles are unverified."),
                inventory=scores)
