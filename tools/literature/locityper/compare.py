"""Compare Locityper qualification runs on the public HG00096 TNNT1 slice and the IGSR trios."""
import csv
import gzip
import hashlib
import json
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def lines(name):
    return [line for line in Path(name).read_text().splitlines() if line and not line.startswith("#")]


def result(prefix):
    with gzip.open(Path(prefix)/"loci/TNNT1/res.json.gz", "rt") as source:
        return json.load(source)


def main():
    with gzip.open("1kgp_genotypes.csv.gz", "rt") as source:
        calls = [r for r in csv.DictReader((s for s in source if not s.startswith("#")), delimiter="\t") if r["locus"] == "TNNT1"]
    require(len(calls) == len({r["sample"] for r in calls}) == 3202, "Cohort or locus changed")
    released = next(r for r in calls if r["sample"] == "HG00096")
    editions = {}
    for edition, original, packaged in (("0.18.0", "direct", "final-genotype"),
                                        ("0.10.9", "legacy-regenotype", "final-legacy")):
        ref, actual = result(original), result(packaged+"/results")
        require(ref == actual, "Direct and wrapped numeric or categorical genotype results differ for "+edition)
        require(actual["genotype"] == released["genotype"], "Disagreement with released HG00096 genotype")
        editions[edition] = dict(genotype=actual["genotype"], quality=actual["quality"],
                                 total_reads=actual.get("total_reads"), original_result_equal=True)
    direct_paf = sorted(lines("TNNT1.paf"))
    require(len(direct_paf) == 3655 and direct_paf == sorted(lines("final-align/results/panel.paf")), "Alignment rows differ")
    with gzip.open("locityper-benchmarking/trio_conc.csv.gz", "rt") as stream:
        deposited = [s.rstrip("\n") for s in stream if s.startswith(("locus\t", "TNNT1\t"))]
    native = lines("final-trio/results/trios.tsv")
    require(native == deposited == lines("upstream-trios.tsv"), "Trio output differs in row, order or value")
    require(len(native) == 1807, "Trio coverage changed")
    require("Skipped 39" in Path("final-trio/WARNINGS.md").read_text(), "Missing trio accounting")
    require("Discarded 153" in Path("final-genotype/WARNINGS.md").read_text(), "Missing bounded-region read warning")
    with open("omicsmatic-0.4.1.jar","rb") as stream:
        jar_sha256 = hashlib.file_digest(stream,"sha256").hexdigest()
    return dict(packaged_jar_sha256=jar_sha256, editions=editions,
                deposited=dict(edition="0.17.3",genotype=released["genotype"],quality=float(released["quality"]),total_reads=int(released["total_reads"])),
                panel_sequences=86,paf_rows=len(direct_paf),paf_exact_rows=True,
                cohort_calls=len(calls),trios=602,missing_trios=39,trio_rows=len(native)-1,
                upstream_trio_exact=True,deposited_trio_exact=True)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
