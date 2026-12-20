"""Check P234 groups and direct hits against Zenodo 18320563 and independent graph traversals."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tarfile
import tempfile

HASHES = {
    "groups": "54720f690bd4bfbbd68bc1da5dbe43bb67961a068beed2c95671ff2bdca4fc4f",
    "susie": "e23ae0d00d52a046680d4285034d63b092ea3b42d48512dd1b8270c57613e8a1",
    "pair_colocalizations": "5509494b6de3a8e20ac4f31dbbb6949dfd6e2c945c47368dac58d855c1ee05d2",
    "gwas_colocalizations": "1ca191315b74ac10f8ae22b6f846d8ea667aa09c6184839df3c034a7decae284",
}
FIELDS = "signal_id cluster_id num_gwas_coloc num_e_coloc num_pc_coloc".split()


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def archive(data, name):
    return data / (name + ".tar.gz")


def study(data, key):
    with tarfile.open(archive(data, key), "r:gz") as tar:
        names = set()
        for member in tar:
            if not member.isfile():
                continue
            tissue = Path(member.name).name.split(".")[0]
            assert tissue not in names
            names.add(tissue)
            with io.TextIOWrapper(tar.extractfile(member), encoding="utf-8") as text:
                yield tissue, csv.DictReader(text, delimiter="\t")
        assert len(names) == 13


def output(folder, name):
    with (folder / (name + ".tsv")).open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def components(neighbors):
    remaining = set(neighbors)
    while remaining:
        node = remaining.pop()
        group, queue = {node}, [node]
        while queue:
            new = neighbors[queue.pop()] & remaining
            queue.extend(new)
            remaining.difference_update(new)
            group.update(new)
        yield sorted(group)


def qtl_checks(data, folder, audit):
    # Traverse the graph independently of Java's union-find. Check both variant lists for every group.
    edges = defaultdict(list)
    for tissue, rows in study(data, "pair_colocalizations"):
        count = 0
        for r in rows:
            count += 1
            if float(r["PP.H4"]) > .75:
                edges[tissue].append(tuple(r["phenotype_" + i + "_id"] + "_cs_" +
                                           str(int(float(r["cs_idx" + i]))) for i in ("1", "2")))
        assert count == int(audit[tissue]["pair_rows"])
        assert len(edges[tissue]) == int(audit[tissue]["pair_pass"])
    observed = defaultdict(dict)
    for r in output(folder, "qtl-groups"):
        table = observed[r["tissue"]]
        assert r["signal_id"] not in table
        table[r["signal_id"]] = r
    totals = Counter()
    for tissue, rows in study(data, "susie"):
        neighbors, sets, lead, kind, locus = {}, defaultdict(set), {}, {}, {}
        count = 0
        for r in rows:
            count += 1
            key = r["phenotype_id"] + "_cs_" + r["cs_id"]
            neighbors.setdefault(key, set())
            sets[key].add(r["variant_id"])
            pip = float(r["pip"])
            if key not in lead or pip > lead[key][0]:
                lead[key] = (pip, r["variant_id"])
            kind[key], locus[key] = r["qtl_type"], r["cluster_id"]
        assert count == int(audit[tissue]["susie_rows"])
        assert len(sets) == int(audit[tissue]["credible_sets"])
        for a, b in edges[tissue]:
            neighbors[a].add(b)
            neighbors[b].add(a)
        for group in components(neighbors):
            r = observed[tissue].pop("-".join(group))
            n = Counter(kind[x] for x in group)
            assert int(r["num_e_coloc"]) == n["eqtl"] and int(r["num_pc_coloc"]) == n["pcqtl"]
            assert {r["cluster_id"]} == {locus[x] for x in group}
            assert r["lead_var_set"].split(";") == sorted({lead[x][1] for x in group})
            assert r["var_set"].split(";") == sorted(set().union(*(sets[x] for x in group)))
            totals["both" if len(n) == 2 else "e_only" if n["eqtl"] else "pc_only"] += 1
            totals["singletons"] += int(len(group) == 1)
            totals["groups"] += 1
    assert not any(observed.values())
    assert totals == dict(e_only=5509, pc_only=4782, both=10597, singletons=10140, groups=20888)
    return dict(totals)


def published_groups(data, folder):
    expected = {}
    for tissue, rows in study(data, "groups"):
        assert rows.fieldnames == FIELDS
        expected[tissue] = Counter(tuple(row[f] for f in FIELDS) for row in rows)
    actual = defaultdict(Counter)
    for row in output(folder, "groups"):
        actual[row["tissue"]][tuple(row[f] for f in FIELDS)] += 1
    assert expected == actual
    assert sum(v.total() for v in actual.values()) == 11301
    return {t: rows.total() for t, rows in sorted(actual.items())}


def direct_checks(data, folder, audit):
    maxima = {k: {} for k in ("tissue_cluster_cs", "variant", "gwas_variant")}
    for tissue, rows in study(data, "gwas_colocalizations"):
        count = passed = 0
        for r in rows:
            h4 = float(r["PP.H4"])
            count += 1
            passed += h4 > .75
            study_id, hit = r["gwas_id"], r["gwas_hit"]
            name = r["phenotype_id"]
            col = 0 if "_e_" in name else 1
            cluster = name.split("_e_" if col == 0 else "_pc")[0]
            cs = (tissue, study_id, cluster, str(int(float(r["gwas_cs_idx"]))))
            for scope, key in [("tissue_cluster_cs", cs), ("variant", hit), ("gwas_variant", (study_id, hit))]:
                values = maxima[scope].setdefault(key, [-1., -1.])
                values[col] = max(values[col], h4)
        assert count == int(audit[tissue]["gwas_rows"]) and passed == int(audit[tissue]["gwas_pass"])
    totals = defaultdict(Counter)
    for r in output(folder, "direct"):
        scope = r["scope"]
        key = {"tissue_cluster_cs": (r["tissue"],r["gwas_id"],r["cluster_id"],r["gwas_cs_idx"]),
               "variant": r["gwas_hit"], "gwas_variant": (r["gwas_id"],r["gwas_hit"])}[scope]
        e, pc = maxima[scope].pop(key)
        for name, value in [("max_e_h4",e), ("max_pc_h4",pc)]:
            assert r[name] == "NA" if value == -1 else float(r[name]) == value
        category = ("neither", "pc_only", "e_only", "both")[2 * int(e > .75) + int(pc > .75)]
        assert r["category"] == category
        totals[scope][category] += 1
        totals[scope]["total"] += 1
        totals[scope]["missing_e"] += e < 0
        totals[scope]["missing_pc"] += pc < 0
    assert not any(maxima.values())
    summary = list(output(folder, "summary"))
    assert len(summary) == 3
    assert totals == {r["scope"]: {k:int(v) for k,v in r.items() if k != "scope"} for r in summary}
    assert [(totals[k]["total"], totals[k]["e_only"] + totals[k]["both"], totals[k]["pc_only"])
            for k in maxima] == [(169835,2033,677), (17229,792,176), (21753,1037,233)]
    return dict(totals)


def verify(data, folder, jar):
    for key, digest in HASHES.items():
        assert sha(archive(data, key)) == digest
    status = json.loads((folder / "analysis-status.json").read_text())
    assert status == {"status":"completed-with-warnings","exit_code":0}
    assert "177092 rows" in (folder / "WARNINGS.md").read_text(encoding="utf-8")
    rows = list(output(folder, "audit"))
    audit = {r["tissue"]: r for r in rows}
    assert len(audit) == len(rows) == 13
    joint = published_groups(data, folder)
    assert set(audit) == set(joint)
    assert all(int(audit[t]["groups"]) == n for t,n in joint.items())
    totals = {k:sum(int(r[k]) for r in rows) for k in rows[0] if k != "tissue"}
    assert totals == dict(gwas_rows=689163, gwas_pass=4521, pair_rows=84756, pair_pass=22402,
                          groups=11301, susie_rows=899228, credible_sets=37315, qtl_groups=20888, tied_leads=7346)
    qtl = qtl_checks(data, folder, audit)
    direct = direct_checks(data, folder, audit)
    return dict(jar_sha256=sha(jar), archives=HASHES, inconsistent_mass=177092, joint_by_tissue=joint, audit=totals,
                direct=direct, qtl=qtl, figure_2_reported=dict(e_only=5605, pc_only=4859, both=10597),
                figure_2_difference=dict(e_only=qtl["e_only"]-5605, pc_only=qtl["pc_only"]-4859,
                                         both=qtl["both"]-10597),
                results={f.name:sha(f) for f in sorted(folder.glob("*.tsv"))})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar","data","report"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O to enable verification assertions")
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp) / "analysis"
        subprocess.run([args.java, "-Xmx2g", "-jar", args.jar, "coloc-signals", "groups",
                        "--gwas", archive(args.data, "gwas_colocalizations"),
                        "--pairs", archive(args.data, "pair_colocalizations"),
                        "--susie", archive(args.data, "susie"), "--out", folder], check=True)
        report = verify(args.data, folder, args.jar)
    with args.report.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    print("Verified all joint groups and direct comparisons. Figure 2 differences remain.",
          report["figure_2_difference"])


if __name__ == "__main__":
    main()
