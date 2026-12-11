"""Independently verify DeStruct joint-library review and the original P011 DLP+ population joins."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import sqlite3
import subprocess
from pathlib import Path


PAPER = ["T0", "2month_DMSO", "1month_sgFANCM", "2month_RP2119"]
CHROMS = {str(x) for x in range(1, 23)} | {"X", "Y"}
EXTRA = ["n_samples", "single_population", "evidence_reads", "evidence_unique_reads", "evidence_cells",
         "chromosome_partition", "span_bp", "support_metric", "review_support", "review_status"]


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def setup_comments(args, reads):
    db = sqlite3.connect(args.work / "independent-comments.sqlite")
    db.execute("PRAGMA journal_mode=OFF")
    db.execute("PRAGMA synchronous=OFF")
    db.execute("CREATE TABLE first_seen(comment TEXT PRIMARY KEY, prediction INTEGER, library TEXT, cell TEXT) WITHOUT ROWID")
    raw_count = 0
    with gzip.open(reads, "rt", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        def entries():
            nonlocal raw_count
            for r in reader:
                raw_count += 1
                yield r["comment"], int(r["prediction_id"]), r["library"], r["cell_id"] or None
        db.executemany("INSERT OR IGNORE INTO first_seen VALUES(?,?,?,?)", entries())
    n = db.execute("SELECT count(*) FROM first_seen").fetchone()[0]
    groups = defaultdict(dict)
    for prediction, lib, count, cells in db.execute(
            "SELECT prediction, library, count(*), count(DISTINCT cell) FROM first_seen GROUP BY prediction, library"):
        groups[prediction][lib] = (count, None, cells)
    db.close()
    return groups, dict(raw_rows=raw_count, distinct_comments=n, duplicate_comments=raw_count-n)


def fixture_groups(folder):
    libfile = folder / "SA123_breakpoint_library_table.csv"
    groups = defaultdict(dict)
    for r in tsv(libfile):
        groups[int(r["prediction_id"])][r["library"]] = (int(r["num_reads"]), int(r["num_unique_reads"]), None)
    # In this original headerless 8-field output both ends share one fragment_id.
    # Numeric library IDs come from the upstream normal/tumour input order. Compare all aggregates.
    reads = folder / "SA123_breakpoint_read_table.csv"
    names = {"0": "normal", "1": "tumour"}
    fragments = defaultdict(set)
    ends = Counter()
    with reads.open(encoding="utf-8", newline="") as f:
        for prediction, library, fragment, end, _, _, _, filtered in csv.reader(f, delimiter="\t"):
            assert filtered in {"True", "False"} and end in {"1", "2"}
            ends[filtered] += 1
            if filtered == "False":
                fragments[(int(prediction), names[library], fragment)].add(end)
    assert all(x == {"1", "2"} for x in fragments.values())
    evidence = Counter((i, lib) for i, lib, _ in fragments)
    assert evidence == Counter({(i, lib): val[0] for i, data in groups.items() for lib, val in data.items()})
    return groups, dict(total_end_rows=sum(ends.values()), retained_end_rows=ends["False"],
                        filtered_end_rows=ends["True"], unfiltered_distinct_fragments=len(fragments),
                        support_rows_matched=len(evidence))


def check(args, name, source, evidence, roster, groups, metric, paper):
    dest = args.work / name
    opt = ["--profile", "p011" if paper else "joint", "--breakpoints", str(source),
           "--read-cells" if paper else "--libraries", str(evidence), "--support-column", metric]
    if not paper:
        manifest = args.work / "fixture-roster.tsv"
        manifest.write_text("library\tpopulation\n" + "".join(f"{l}\t{p}\n" for l,p in roster.items()), encoding="utf-8")
        opt += ["--populations",str(manifest)]
    proc = subprocess.run([str(args.java), "-Xmx" + args.java_heap, "-jar", str(args.jar), "destruct", "review",
                           *opt, "--out", str(dest), "--no-config", "--no-log"],
                          text=True, capture_output=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, (name, proc.returncode, proc.stdout, proc.stderr)
    results = dest / "results"
    canonical = Counter()
    selections, statuses, summary = Counter(), Counter(), Counter()
    checked_source = derived = predicted = source_groups = 0
    selected_it = iter(tsv(results / "selected.tsv"))
    lib_rows = iter(tsv(results / "library_support.tsv"))
    for before, after in zip(tsv(source), tsv(results / "predictions.tsv"), strict=True):
        predicted += 1
        assert list(after) == list(before) + EXTRA
        assert {k:after[k] for k in before} == before
        checked_source += len(before)
        ident = int(before["prediction_id"])
        libs = groups.get(ident,{})
        populations = {roster[lib] for lib,(n,_,_) in libs.items() if n>0}
        read_count = sum(v[0] for v in libs.values())
        unique_count = None if paper else sum(v[1] for v in libs.values())
        cells = sum(v[2] for v in libs.values()) if paper else None
        # The Java table preserves breakpoint order but the order of libraries can follow the source.
        seen = set()
        for _ in libs:
            row = next(lib_rows)
            lib = row["library"]
            assert int(row["prediction_id"]) == ident and lib not in seen
            seen.add(lib)
            n,u,c = libs[lib]
            assert (row["population"],int(row["num_reads"]),row["num_unique_reads"],row["n_cells"]) == (
                roster[lib],n,"NA" if u is None else str(u),"NA" if c is None else str(c))
            source_groups += 1
        a,b = (before["chromosome_"+j].removeprefix("chr") for j in "12")
        inside = int(a in {"6","8","13"}) + int(b in {"6","8","13"})
        zone = "noncanonical" if not {a,b}.issubset(CHROMS) else ["outside","mixed","both_implicated"][inside]
        n = len(populations)
        pop = next(iter(populations)) if n==1 else "NA"
        if zone != "noncanonical":
            canonical[n] += 1
        size = str(abs(int(before["position_1"]) - int(before["position_2"]))) if a==b else "NA"
        threshold_count = read_count if metric=="evidence_reads" else int(before[metric])
        if paper and zone=="noncanonical":
            state = "NONCANONICAL"
        elif n==0: state = "NO_EVIDENCE"
        elif n>1: state = "SHARED"
        elif paper and zone=="mixed": state = "MIXED_BREAKENDS"
        elif paper and zone=="both_implicated": state = "IMPLICATED_CHROMOSOMES"
        elif threshold_count < (3 if paper else 1): state = "BELOW_MINIMUM"
        else: state = "SELECTED"
        expected = [str(n),pop,str(read_count), "NA" if unique_count is None else str(unique_count),
                    "NA" if cells is None else str(cells),zone,size,metric,str(threshold_count),state]
        assert [after[k] for k in EXTRA] == expected, (ident, after, expected)
        derived += len(EXTRA)
        if state=="SELECTED":
            assert next(selected_it) == after
            selections[pop] += 1
        statuses[state] += 1
        summary[before["type"],zone,state] += 1
    assert next(lib_rows, None) is None and next(selected_it, None) is None
    result_summary = {(x["type"],x["chromosome_partition"],x["review_status"]):int(x["predictions"])
                      for x in tsv(results/"summary.tsv")}
    assert summary == result_summary
    return dict(case=name, metric=metric, breakpoint_rows=predicted, original_cells_verified=checked_source,
                review_cells_verified=derived, library_rows_verified=source_groups, selected_rows=sum(selections.values()),
                selected_by_population=dict(selections), canonical_breakpoints=sum(canonical.values()),
                canonical_by_supporting_populations=dict(canonical), review_status_counts=dict(statuses),
                outputs={f.name:sha(f) for f in sorted(results.iterdir())})


def main(args):
    args.work.mkdir(parents=True, exist_ok=False)
    b = args.study / "COLO320DM__destruct_breakpoints.tsv"
    cells = args.study / "COLO320DM-destruct-reads-cells.csv.gz"
    assert sha(b) == "12e51ba0a5ea684090abaa63e157238715da6078eefeafc7f6db0d0ca1ff235e"
    assert sha(cells) == "b3fe7225f1fe6077bc2591391e2b575ddebabb89e8cc9ae8c7f9deafaebeee21"
    fix = args.mondrian
    pins = json.loads(Path("docs/literature/destruct/NATIVE-REFERENCES.json").read_text())["members"]
    for f in ("SA123_breakpoint_table.csv", "SA123_breakpoint_library_table.csv", "SA123_breakpoint_read_table.csv"):
        assert sha(fix / f) == pins["breakpoint_testdata/" + f]["sha256"]
    g, fragments = fixture_groups(fix)
    fixture = check(args, "mondrian-joint", fix/"SA123_breakpoint_table.csv", fix/"SA123_breakpoint_library_table.csv",
                    {"tumour":"tumour", "normal":"normal"}, g, "num_reads", False)
    g, join = setup_comments(args, cells)
    assert join == dict(raw_rows=1420302, distinct_comments=710151, duplicate_comments=710151)
    roster = {"COLO320DM_"+s:s for s in PAPER}
    study = [check(args, "p011-"+m, b, cells, roster, g, m, True) for m in ("num_reads", "evidence_reads")]
    assert [r["breakpoint_rows"] for r in study] == [193899,193899]
    assert [r["selected_by_population"] for r in study] == [
        dict(zip(PAPER,[3140,2642,1927,1060],strict=True)),dict(zip(PAPER,[3825,3178,2012,1127],strict=True))]
    assert study[0]["canonical_by_supporting_populations"] == {1:111746,2:66888,3:8404,4:4975}
    runs = [fixture] + study
    return dict(status="PASS", jar_sha256=sha(args.jar), source_study="P011", scope="Post-call review on original released joint predictions and read/cell assignments; threshold not explicitly implemented in the released plotting script.",
                source_inputs={p.name:sha(p) for p in (b,cells)}, paper_global_comment_join=join,
                mondrian_raw_fragment_check=fragments, cases=runs,
                summed_prediction_checks=sum(r["breakpoint_rows"] for r in runs),
                summed_original_cells=sum(r["original_cells_verified"] for r in runs),
                summed_review_cells=sum(r["review_cells_verified"] for r in runs),
                summed_library_rows=sum(r["library_rows_verified"] for r in runs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("jar","study","mondrian","work","receipt"):
        parser.add_argument("--"+flag,type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--java-heap",default="3g")
    opts=parser.parse_args()
    if opts.receipt.exists(): parser.error("Use a new receipt path")
    opts.receipt.write_text(json.dumps(main(opts),indent=2)+"\n",encoding="utf-8")
