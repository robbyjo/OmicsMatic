"""Summarize direct numerical checks separately from study-publication agreement."""
import csv
import hashlib
import json
import statistics
from pathlib import Path


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def agreement(records):
    x = [float(r["computed"]) for r in records]
    y = [float(r["published"]) for r in records]
    significant = [float(r["computed_fdr"]) < 0.05 for r in records]
    reference = [float(r["published_fdr"]) < 0.05 for r in records]
    return dict(effects=len(x), pearson=statistics.correlation(x, y),
                direction_matches=sum((a > 0) == (b > 0) for a, b in zip(x, y)),
                max_absolute_effect_difference=max(abs(a-b) for a, b in zip(x, y)),
                effects_within_1e_6=sum(abs(a-b) <= 1.e-6 for a, b in zip(x, y)),
                computed_fdr_below_0_05=sum(significant), published_fdr_below_0_05=sum(reference),
                both_fdr_below_0_05=sum(a and b for a, b in zip(significant, reference)))


def main():
    final = Path("final")
    runs = ("all", "development", "young", "middle", "late", "trends", "disorder", "oldcustom", "newcustom", "binary")
    checks = {run: {r["check"]: dict(values=int(r["n"]), max_absolute_difference=float(r["max_abs"]),
                                      max_scaled_difference=float(r["max_scaled"]))
                    for r in rows(final/run/"direct-comparison.tsv")} for run in runs}
    studies = {}
    for run in (*runs[:5], "disorder", "case-control"):
        records = rows(final/run/"publication-comparison.tsv")
        studies[run] = {label: agreement([r for r in records if r["contrast"] == label])
                        for label in sorted({r["contrast"] for r in records})}
    trends = rows(final/"trends"/"results"/"age-trends.tsv")
    study = json.loads(Path("study-summary.json").read_text())
    with Path("crumblr.jar").open("rb") as f:
        sha = hashlib.file_digest(f,"sha256").hexdigest()
    assert study["lifespan_donors"] == 284 and study["lifespan_nuclei"] == 1307674
    assert all(c["max_scaled_difference"] < 1.e-8 for run in checks.values() for c in run.values())
    assert sum(r["effects"] for r in studies["case-control"].values()) == 270
    result = dict(qualified_on="2026-12-04", packaged_jar_sha256=sha, study=study, direct=checks,
                  original_versions={"0.99.6": dict(crumblr_revision="7aea7ac1d8e0f280e10d64f59e4faf1fb755c5eb",
                                                     variancePartition="1.33.11"),
                                     "1.4.5": dict(crumblr_revision="e2af7a6728fe96dc403c7a5f7554a75bf1f8ef00",
                                                  variancePartition="1.36.3")},
                  publication=studies, lifespan_trends=dict(populations=len(trends),
                      lower_BIC_for_log_age=sum(float(r["log_BIC"]) < float(r["linear_BIC"]) for r in trends)),
                  interpretation="The direct comparisons test implementation parity. The published effects are independent benchmarks. "
                  "All 284 lifespan donors and the total nucleus count match. The authors' original metadata and fitted objects were not available for comparison. "
                  "For the cross-disorder study, the multilevel model estimates contrasts jointly, and the case/control comparison refits counts and weights for each phenotype. "
                  "Donors with a listed comorbidity enter each applicable binary case group.")
    Path("QUALIFICATION.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
