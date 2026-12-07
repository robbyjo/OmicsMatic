"""Publish the four-chromosome study follow-up and the dated catalog completion estimate."""
import argparse
from collections import Counter
import json
import subprocess
from pathlib import Path

import finestructure_catalog as catalog
from paper_role_publication import require, update_outputs

SNAPSHOTS = (
    ("2026-11-23", "4853aece34ed8eac483059c7f6b26b18a7f2e7a6", 152, 258),
    ("2026-11-30", "0acd6b71b7767f9d4bda478d9aa54ebd52cc78f8", 198, 234),
    ("2026-12-07", "1203dcea899778d1fe19aef26b4ed8209f3873ae", 337, 221),
)
INITIAL = SNAPSHOTS[-1][1]
SCIENCE = "d7e4f849be4aec531302e6e54fc4b9856c5e230e"
VALIDATED = {"native-subset-validated", "upstream-adapter-validated"}
ADDITIONS = ("P180-PANEL-REFERENCES.json", "P180-PHASE-INVENTORY.json", "P180-CHR22-EM.json",
             "P180-PAINT.json", "COMBINE-FOUR-CHROMOSOMES.json")


def estimate():
    path = catalog.DATA + "/tool-inventory.json"
    history = []
    labels = []
    for date, commit, validated, missing in SNAPSHOTS:
        records = json.loads(catalog.raw_git(commit, path))
        status = {row["id"]: row["implementation_status"] for row in records}
        require(sum(v in VALIDATED for v in status.values()) == validated and
                sum(v == "missing" for v in status.values()) == missing, "Dated inventory changed")
        history.append(status)
        labels.append(f"[{date}](https://github.com/robbyjo/OmicsMatic/blob/{commit}/{path})")

    def resolved(start, finish):
        return sum(status == "missing" and finish.get(key) in VALIDATED for key, status in start.items())

    a, b, c = history
    weekly = [resolved(a, b), resolved(b, c)]
    recovered = resolved(a, c)
    discovered = sum(status == "missing" and name not in a for name, status in c.items())
    coverage = Counter(row["paper_count"] for row in records if row["implementation_status"] == "missing")
    require(weekly == [30, 88] and recovered == 117 and discovered == 83 and
            coverage == {1: 206, 2: 9, 3: 3, 4: 1, 5: 1, 6: 1}, "Backlog movement changed")
    remaining = SNAPSHOTS[-1][3]
    net = SNAPSHOTS[0][3] - remaining
    return (f"**Estimated time for the remaining {remaining} named tools.** Over 14 days, {recovered} tools on the November 23 "
            f"missing list became validated. At that rate, a fixed list of {remaining} would take about {remaining*2/recovered:.1f} weeks. "
            f"The two weeks resolved {weekly[0]} and {weekly[1]} previously missing tools, giving a range of "
            f"{remaining/max(weekly):.1f}–{remaining/min(weekly):.1f} weeks before access or runtime delays. "
            f"Another {discovered} of today's missing tools were newly cataloged. The net backlog fell by {net} over 14 days, "
            f"equivalent to about {remaining*2/net:.0f} weeks if discovery continues at the same rate. "
            f"Of the {remaining}, {coverage[1]} appear in a single paper. Data availability and licensing leave the full completion date uncertain. "
            + " · ".join(labels))


def evidence(science):
    hashes = {}
    additions = list(ADDITIONS)
    separate_control = "ORIGINAL-CHROMOPAINTER.json"
    published = subprocess.run(["git", "cat-file", "-e", f"{science}:{catalog.DIR}{separate_control}"],
                               cwd=catalog.ROOT, capture_output=True)
    if published.returncode == 0:
        additions.append(separate_control)
    for filename in additions:
        raw = catalog.raw_git(science, catalog.DIR + filename)
        require((catalog.ROOT / catalog.DIR / filename).read_bytes() == raw, "Published receipt differs: " + filename)
        require(json.loads(raw)["status"] == "PASS", "Receipt failed: " + filename)
        hashes[filename] = catalog.sha(raw)
    study = catalog.read("P180-PAINT.json")
    require(study["jar_sha256"] == catalog.read("BUILD.json")["jar_sha256"] and
            study["recipients"] == 36 and study["report_panel_people"] == 926 and
            study["calibration_chromosomes"] == [1, 4, 15, 22], "Study inputs differ")
    require(study["clustering_release"] == "0.0.2" and study["reported_clustering_release"] == "4.1.1" and
            study["burnin"] == 100000 and study["iterations"] == 2000000 and study["thin"] == 10000 and
            study["mcmc"]["complete_partitions_and_numbers_exact"] and study["tree"]["complete_fitted_newick_exact"],
            "Clustering evidence differs")
    require(all(v["all_five_scientific_matrix_bytes_exact"] and v["counts_checked"] == 36*36
                for v in study["fixed_paintings"]) and len(study["fixed_paintings"]) == 4 and
            sum(r["ordered_nonself_pairs"] for r in study["combined_nonself_copying_by_region"]) == 1260 and
            len(study["original_combined_matrix_sha256"]) == 5 and study["c_factor"] > 0,
            "Painting and combination evidence differs")
    combine = catalog.read("COMBINE-FOUR-CHROMOSOMES.json")
    require(combine["jar_sha256"] == study["jar_sha256"] and combine["painting_prefixes"] == 4 and
            combine["eligible_cells"] == 1260 and float(combine["c_factor_original_printed"]) == study["c_factor"] and
            combine["native_absolute_difference"] <= study["c_factor"] * 1e-12, "Independent calibration differs")
    for painting, inputs in zip(study["fixed_paintings"], combine["input_sha256_by_painting"], strict=True):
        require(painting["original_matrix_sha256"] == {k + ".out": v for k, v in inputs.items()},
                "Independent calibration used different painting inputs")
    require(study["original_combined_matrix_sha256"] ==
            {k + ".out": v["direct_and_packaged_sha256"] for k, v in combine["tables"].items()},
            "Original combined scientific outputs differ")
    if separate_control in additions:
        tutorial = catalog.read(separate_control)
        longer = tutorial["cases"]["em"]
        require(tutorial["jar_sha256"] == study["jar_sha256"] and
                longer["recipients"] == 9 and longer["donor_groups"] == 93 and longer["iterations"] == 10 and
                longer["all_em_bytes_equal"] and longer["emitted_em"]["rows"] == 99 and len(longer["matrices"]) == 6,
                "Long source EM tutorial differs")
    total_markers = sum(v["markers"] for v in study["phase_inputs"].values())
    require(sum(v["genotype_fields_verified"] for v in study["phase_inputs"].values()) == total_markers*36,
            "Phased genotype dimensions differ")
    return study, total_markers, dict(science_commit=science, evidence_sha256=hashes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--p041-supplement", required=True, type=Path)
    parser.add_argument("--science-commit", default=SCIENCE)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    study, sites, receipt = evidence(args.science_commit)
    before, first = catalog.transition(args.xml_cache, args.p041_supplement)
    for name, data in first.items():
        require(catalog.raw_git(INITIAL, name) == data, "Initial published catalog cannot be reproduced: " + name)
    notes = dict(catalog.NOTES)
    nfocus = sum(study["fitted_tree_sasun_mrca_counts"].values())
    notes["P180"] = (f"The 86 labels in Fig. S10 identify 915 of 926 people. The clade containing all 36 Armenians also contains "
                     f"five other individuals. Direct and packaged painting agreed on {sites:,} sites across four autosomes in the "
                     f"36 available genomes. The combined correction factor was {study['c_factor']:.9g}. In the independent "
                     f"0.0.2 clustering, the common ancestor of the five Sasun samples included {nfocus} people. "
                     f"All five shared a sampled cluster in {study['sasuns_in_one_cluster_draws']} of {study['mcmc']['records']} draws. "
                     f"The authors used 4.1.1 and a larger, genome-wide panel.")
    _, after = catalog.transition(args.xml_cache, args.p041_supplement, notes=notes, followup=receipt)
    intro = after[catalog.HANDOVER].decode()
    require(intro.count(catalog.PRIORITY) == 1, "Next-priority paragraph differs")
    after[catalog.HANDOVER] = intro.replace(catalog.PRIORITY, catalog.PRIORITY + "\n\n" + estimate()).encode()
    update_outputs(catalog.ROOT, catalog.DATA, catalog.SUMS, dict(before, **first), after, args.apply)
    print(json.dumps(catalog.totals(), sort_keys=True))


if __name__ == "__main__":
    main()
