"""Aggregate the private comparison outputs into an identifier-free scientific receipt."""
import argparse
import csv
import hashlib
import json
import zipfile
from pathlib import Path
from original_compare import compare


def load(path):
    return json.loads(path.read_text())


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--runs", type=Path, required=True)
    p.add_argument("--study", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--release-jar", type=Path, required=True)
    args = p.parse_args()
    runs = args.runs
    study = args.study
    jar_hash = digest(args.jar)
    cases = []
    for tissue in ["epithelium", "mesenchyme"]:
        for method in ["dem", "cistarget"]:
            for mode in ["all", "without-promoters"]:
                key = tissue + "-" + mode
                packaged = runs / (key + "-packaged-" + method)
                if method == "cistarget":
                    direct = runs / (key + "-direct-ctx")
                else:
                    direct = runs / ((tissue if mode == "all" else key) + "-direct-dem")
                with (packaged / "status.tsv").open() as f:
                    status = next(csv.DictReader(f, delimiter="\t"))
                assert status["status"] == "completed" and status["exit_code"] == "0"
                with (packaged / "summary.tsv").open() as f:
                    summary = next(csv.DictReader(f, delimiter="\t"))
                assert (summary["collection"],summary["set"],summary["method"],summary["mode"]) == ("Topics","Topic1",method,mode)
                run = dict(tissue=tissue, method=method, region_mode=mode, collection="Topics", target="Topic1",
                           actual_jar_sha256=jar_hash, packaged_exit=0, foreground_queries=int(summary["foreground"]),
                           background_queries=int(summary["background"]), comparison=compare(packaged, direct))
                assert run["comparison"]["enriched_motifs"] == int(summary["motifs"])
                assert run["comparison"]["mapping_rows"] == int(summary["mapped_pairs"])
                if method == "cistarget":
                    run["rank_guard"] = load(runs / (key + "-guard.json"))
                    runtime = load(packaged / "runtime.json")
                    assert runtime["database_region_universe"] == run["rank_guard"]["universe_regions"] == 1837304
                    run["database_region_universe"] = runtime["database_region_universe"]
                    with (packaged / "mapping.tsv").open() as f:
                        actual = {r["Query"] for r in csv.DictReader(f, delimiter="\t")}
                    assert actual == set((runs / (key + "-required.txt")).read_text().splitlines())
                else:
                    selected = runs / (tissue + ("-selected" if mode == "all" else "-distal-selected"))
                    effective = {k:set() for k in ["foreground","background"]}
                    with (packaged / "effective-regions.tsv").open() as f:
                        for row in csv.DictReader(f,delimiter="\t"):
                            effective[row["group"]].add(row["region_id"])
                    for grp in effective:
                        assert effective[grp] == set((direct / (grp + "-query.txt")).read_text().splitlines())
                        assert effective[grp] == set((selected / (grp+"-query.txt")).read_text().splitlines())
                        run[grp + "_db_regions"] = len((selected/(grp+"-database.txt")).read_text().splitlines())
                    run["shared_db_regions"] = len(set((selected/"foreground-database.txt").read_text().splitlines()) &
                                                  set((selected/"background-database.txt").read_text().splitlines()))
                run["zero_enrichment_reported"] = int(summary["motifs"]) == 0 and (packaged/"WARNINGS.md").is_file()
                cases.append(run)
    runtime = load(runs / "epithelium-all-packaged-dem/runtime.json")
    controls = {method:load(runs/("control-final-"+method+".json")) for method in ["dem","cistarget"]}
    control = runs / "control-verified"
    for label in ["full","paper","equality","three-equalities"]:
        with (control/(label+".tsv")).open() as f, (control/(label+"-hits.tsv")).open() as h:
            controls["dem_"+label] = dict(motifs=sum(1 for _ in f)-1, hits=sum(1 for _ in h)-1)
    controls["background_cap_5"] = {k:v["size"] for k,v in load(control/"background.json").items()}
    release_controls = {name:load(runs/("revised-final-"+name+".json")) for name in ["cistarget","dem"]}
    shared_entries = {}
    with zipfile.ZipFile(args.jar) as study_jar, zipfile.ZipFile(args.release_jar) as final_jar:
        for name in ["org/jlinalg/cli/PyCisTargetOriginal.class", "org/jlinalg/pycistarget/original.py",
                     "org/jlinalg/cli/FollowupSupport.class", "org/jlinalg/cli/OwnedProcesses.class"]:
            before,after=study_jar.read(name),final_jar.read(name)
            assert before == after
            shared_entries[name]=hashlib.sha256(before).hexdigest()
    report = dict(status="PASS", jar_sha256=jar_hash, final_control_jar_sha256=digest(args.release_jar),
        release_original_controls=release_controls, identical_original_entries_sha256=shared_entries, source_commit=runtime["source_commit"], source_version="1.0a2",
        packages=runtime["packages"], python=runtime["python"], source_sha256=runtime["source_sha256"],
        scope="Human donor-derived Topic1 region sets in two tissue models, all 5,876 human SCREEN v10 clustered motifs; conditional enrichment and cistromes.",
        human_runs=cases, numerical_controls=controls, failure_controls=load(runs/"failure-controls/report.json"),
        inputs=dict(study_code_revision="6bf543f82433b792940b17acbe06b6acccdcf187",
            region_sets_sha256={k:digest(study/(k+"-topics.tsv")) for k in ["epithelium","mesenchyme"]},
            transcript_start_source="Ensembl GRCh38 release 113 protein-coding transcript starts, unshifted",
            transcript_starts_sha256=digest(study/"human-grch38-ensembl113-protein-coding-tss.tsv"),
            official_scores_sha1="07b5e527d2ed082e081e439e68dffa77b5f6129c",
            motif_to_tf_annotations_sha256=digest(study/"motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"),
            rankings_cache=dict(complete_source_regions=1837304,all_motifs=5876,
                verified_fields=10003, verified_spans_sha256="13f86d8507260f7a6ca8102f31fd953520ed9123e78c4c689c8a730c23a1c079",
                selected_field_roster_sha256="36b8cbbb2aa12b69e09fbb683b38f0d3f60b5fa0e1e4cc6b729e60e8d8de904d")),
        limitations=["These reconstructed donor-derived topics differ from both original full-tissue models.",
                     "The study did not publish its installed pycisTarget commit or live Ensembl annotation release.",
                     "The source-region ranking cache covers only declared Topic1 requirements, with every used column verified.",
                     "The original unbalanced 1.0a2 background selector can return more than its nominal cap.",
                     "The results concern topic-set enrichment; additional differential-accessibility sets and full eGRN inference are outside this comparison."])
    with args.out.open("x") as out:
        json.dump(report,out,indent=2,allow_nan=False)
        out.write("\n")
