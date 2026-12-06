"""Qualify KIN comparisons directly against the two checksum-pinned public publisher workbooks.

Install openpyxl 3.1.5. Run with --jar FILE --work NEW_DIR --out AGGREGATE.json.
Supply --include-mapped-specimens to add the two explicitly remapped contrasts.
The workspace holds the row-level temporary files. Only allowlisted counts, source
fingerprints and the producer identity are written to the requested aggregate.
"""
import argparse
import hashlib
import json
from pathlib import Path
import urllib.request

import study_tables as tables
from study_references import FILES, PAPERS

SOURCES = ("41586_2024_8420_MOESM4_ESM.xlsx", "41586_2025_9799_MOESM3_ESM.xlsx")
PRODUCER = "6e4c3c9969f57430663b2015e64a391f1f7f3f7842c54937dd5c86b46aac8686"
METRICS = ("matched_pairs", "expected_only", "observed_only", "both_relationships_available",
           "exact_relationship_matches", "both_degrees_recognized", "matching_degree_bins")
CONTRASTS = (("all-authentict", "deam-zero"), ("all-hapcon", "deam-hapcon"),
             ("all-authentict", "all-hapcon"), ("deam-zero", "deam-hapcon"))


def publisher_files(references):
    references.mkdir(exist_ok=True)
    public = {}
    for name in SOURCES:
        paper, pmc, doi = next(v for k, v in PAPERS.items() if k in name)
        url = "https://pmc-oa-opendata.s3.amazonaws.com/" + pmc + "/" + name
        path = references / name
        if not path.exists():
            with urllib.request.urlopen(url, timeout=90) as stream:
                data = stream.read()
            if hashlib.sha256(data).hexdigest() != FILES[name]:
                raise ValueError("Publisher file hash differs: " + name)
            with path.open("xb") as out:
                out.write(data)
        if tables.digest(path) != FILES[name]:
            raise ValueError("Local publisher file hash differs: " + name)
        public[paper] = dict(source=url, doi=doi, sha256=FILES[name], bytes=path.stat().st_size)
    return public


def verified_contrast(jar, work, label, expected, observed, mode):
    result = tables.compare(jar, work, label, expected, observed)
    left = {tables.key(r) for r in tables.tsv(expected)}
    right = {tables.key(r) for r in tables.tsv(observed)}
    reported = tables.tsv(work / label / "pairs.tsv")
    keys = [tables.key({"Pair": r["expected_pair"] or r["observed_pair"]}) for r in reported]
    if len(keys) != len(set(keys)) or set(keys) != left | right or not result["all_emitted_records_independently_checked"]:
        raise ValueError("Original and packaged pair coverage differ")
    metrics = {name: result[name] for name in METRICS}
    if any(type(value) is not int or value < 0 for value in metrics.values()):
        raise ValueError("Expected scalar nonnegative counts")
    return dict(comparison=label, identifier_matching=mode, **metrics, independently_verified_pair_rows=len(keys),
                independently_verified_field_differences=sum(result["differences_by_field"].values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--include-mapped-specimens", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled to verify the publisher tables")
    jar = args.jar.resolve()
    if tables.digest(jar) != PRODUCER or jar.stat().st_size != 250241197:
        raise ValueError("Use the published KIN producer identified in BUILD.json")
    work = args.work.resolve()
    work.mkdir(exist_ok=True)
    refs = work / "references"
    public = publisher_files(refs)
    runs = work / "comparisons"
    runs.mkdir()
    ranis = tables.p025(refs / SOURCES[0], runs)
    shimao = tables.p071(refs / SOURCES[1], runs)
    p025, p071 = [], []
    for level in ("individual", "specimen"):
        for a, b in CONTRASTS:
            column = level + "-" + a + "-vs-" + b
            p025.append(verified_contrast(jar, runs, column, ranis[level+"-"+a]["file"], ranis[level+"-"+b]["file"], "literal"))
    if args.include_mapped_specimens:
        for a,b in CONTRASTS[:2]:
            left,right = ranis["specimen-"+a]["file"],ranis["specimen-"+b]["file"]
            mapped = tables.match_specimen_names(left, right, runs / ("mapped-"+b+".tsv"))
            p025.append(verified_contrast(jar, runs, "matched-specimen-"+a+"-vs-"+b, left, mapped, "validated_deam_suffix_bijection"))
    for other in ("read","lcmlkin","ancibd"):
        p071.append(verified_contrast(jar, runs, "shimao-kin-vs-"+other, shimao["kin"]["file"], shimao[other]["file"], "literal"))
    kin_rows = tables.tsv(shimao["kin"]["file"])
    available = [r for r in kin_rows if not tables.blank(r["Relatedness"])]
    retained_targets = {sample for row in available for sample in tables.key(row)}
    record = dict(status="PASS", jar_sha256=PRODUCER, jar_bytes=jar.stat().st_size, public_sources=public,
                  P025=dict(source_rows=sum(item["count"] for item in ranis.values()), original_tables=len(ranis),
                            literal_cases=8, mapped_cases=len(p025)-8, cases=p025),
                  P071=dict(candidate_rows=len(kin_rows), nonmissing_kin_rows=len(available),
                            targets_with_kin_calls=len(retained_targets), cases=p071),
                  scope="Comparisons of released supplementary tables. The optional specimen alias is derived from the complete endpoint sets in P025 sheets S2.3 and S2.4.")
    if tables.digest(jar) != PRODUCER or any(tables.digest(refs/name) != FILES[name] for name in SOURCES):
        raise ValueError("An input changed during verification")
    with args.out.open("x", encoding="utf-8") as out:
        json.dump(record, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
