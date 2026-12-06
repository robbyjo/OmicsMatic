"""Check native MCC against both official BEAST2 releases on the public primate posteriors."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import statistics


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def checked(cmd, log):
    with log.open("wb") as handle:
        subprocess.run([str(s) for s in cmd], stdout=handle, stderr=subprocess.STDOUT, check=True)


def table(path):
    with path.open(newline="", encoding="utf8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def verify(direct, native, original_version, mode, filename, actual_mode):
    """Align by complete descendant sets. Separate parsed output branch lengths from input node annotations."""
    scores = table(native / "tree-scores.tsv")
    with (direct / "direct-scores.tsv").open() as handle:
        raw_scores = [(int(i), float(s)) for i, s in csv.reader(handle, delimiter="\t")]
    assert len(scores) == len(raw_scores) and raw_scores
    score_diffs = []
    for (index, expected), row in zip(raw_scores, scores, strict=True):
        assert int(row["input_tree"]) == index
        score_diffs.append(abs(float(row["log_clade_credibility"]) - expected))
    assert max(score_diffs) == 0
    best = max(s for i, s in raw_scores)
    index = next(i for i, s in raw_scores if s == best)
    target_rows = table(native / "target-nodes.tsv")
    target = {tuple(json.loads(row["taxa_json"])): row for row in target_rows}
    by_node = {row["node"]: row for row in target_rows}
    clades = {tuple(json.loads(row["taxa_json"])): row for row in table(native / "clades.tsv")}
    errors = []
    def check(value, expected):
        diff = abs(float(value) - float(expected))
        assert math.isfinite(diff) and diff <= 1e-9, (filename, original_version, mode, value, expected)
        errors.append(diff)

    with (direct / "direct-clades.tsv").open() as handle:
        original_clades = {tuple(row[0].split("\x1f")): row[1:] for row in csv.reader(handle, delimiter="\t")}
    assert set(original_clades) == set(clades)
    numeric = ("mean", "median", "hpd95_low", "hpd95_high", "minimum", "maximum")
    for key, expected in original_clades.items():
        row = clades[key]
        assert int(row["occurrences"]) == int(expected[0])
        check(row["posterior"], int(expected[0]) / len(scores))
        for field, val in zip(numeric, expected[1:], strict=True):
            check(row[field], val)
    clade_stats = len(errors)
    original_nodes = table(direct / "direct-target.tsv")
    assert {tuple(row["members"].split("\x1f")) for row in original_nodes} == set(target)
    fields = {"posterior": ["posterior"], "height": ["mean"], "height_median": ["median"],
              "height_95%_HPD": ["hpd95_low", "hpd95_high"], "height_range": ["minimum","maximum"],
              "CAheight_mean": ["ca_mean"], "CAheight_median": ["ca_median"],
              "CAheight_95%_HPD": ["ca_hpd95_low","ca_hpd95_high"], "CAheight_range": ["ca_minimum","ca_maximum"]}
    with (direct / "direct-ca-draws.tsv").open() as handle:
        ca = {tuple(row[0].split("\x1f")): list(map(float,row[1:])) for row in csv.reader(handle,delimiter="\t")}
    def ca_stats(draws):
        values = sorted(draws)
        width = math.floor(.95*len(values) + .5)
        i = min(range(len(values)-width+1), key=lambda i: values[i+width-1]-values[i])
        return dict(zip(("ca_mean","ca_median","ca_hpd95_low","ca_hpd95_high","ca_minimum","ca_maximum"),
                        (sum(draws)/len(values),statistics.median(values),values[i],values[i+width-1],values[0],values[-1]), strict=True))
    old_differences = []
    ca_fields = 0
    for original in original_nodes:
        key = tuple(original["members"].split("\x1f"))
        row = target[key]
        if original["parent"]:
            parent = by_node[row["parent"]]
            assert tuple(original["parent"].split("\x1f")) == tuple(json.loads(parent["taxa_json"]))
            check(float(parent["output_height"]) - float(row["output_height"]), original["length"])
        else:
            assert not row["parent"]
        padded = None
        if actual_mode == "ca":
            expected = ca_stats(ca[key])
            for col,v in expected.items():
                check(row[col],v)
                ca_fields += 1
            if original_version == "2.6.0":
                padded = ca_stats(ca[key] + [0.] * (raw_scores[0][0]-1))
        for field, names in fields.items():
            if original[field]:
                for n, v in zip(names, original[field].split(","), strict=True):
                    if field.startswith("CAheight") and padded is not None:
                        old_differences.append(abs(float(row[n]) - float(v)))
                        check(padded[n], v)
                    else:
                        check(row[n], v)
    info = (native / "manifest.yaml").read_text()
    import re
    assert re.search(r"(?m)^\s*selected_input_tree:\s*" + str(index) + r"\s*$", info), info
    return {"input": filename, "release": original_version, "height_mode": mode, "native_height_mode": actual_mode,
            "denominator": len(scores), "clades": len(clades), "score_count": len(scores), "target_nodes": len(target),
            "clade_statistics_compared": clade_stats, "original_metadata_and_edges_compared": len(errors)-clade_stats,
            "maximum_absolute_error": max(errors), "maximum_absolute_score_error": max(score_diffs),
            "retained_common_ancestor_fields_compared": ca_fields,
            "legacy_CA_metadata_fields_compared_with_included_zero_slots": len(old_differences),
            "legacy_CA_metadata_fields_differing_from_retained_over_1e-9": sum(d>1e-9 for d in old_differences),
            "legacy_CA_metadata_max_abs_difference_from_retained": max(old_differences, default=0),
            "selected_input_tree": index, "exact_score_ties": sum(x == best for _,x in raw_scores)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--direct-only", action="store_true", help="Prepare authentic original products first")
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    oracle = Path(__file__).with_name("native_oracle.java")
    short, long = "primate-mtDNA.trees", "primate-mtDNA_long.trees"
    cases = [(short, 10, mode) for mode in ("keep","mean","median","ca")] + [(long,20,"ca")]
    receipt = {"status":"PASS", "inputs":{f:digest(args.refs/f) for f in (short,long)}, "controls":[]}
    for release in ("2.6.0","2.6.7"):
        original = args.refs/release/"beast.jar"
        classes = args.work/("classes-" + release)
        classes.mkdir(exist_ok=True)
        checked(["javac","-cp", original, "-d", classes, oracle], args.work/("javac-" + release + ".log"))
        for name, burn, mode in cases:
            src = args.refs/name
            case = f"{name}-{burn}-{mode}-{release}"
            direct = args.work/case
            direct.mkdir(exist_ok=True)
            tree = direct/"annotated.tree"
            if not (direct/"direct-ca-draws.tsv").exists() or not (direct/"oracle.done").exists():
                checked(["java","-Xmx1100m","-Djava.awt.headless=true","-cp",original,
                         "beast.app.treeannotator.TreeAnnotator","-burnin",burn,"-heights",mode,src,tree],direct/"treeannotator.log")
                assert tree.is_file() and tree.stat().st_size > 0
                checked(["java","-Xmx1100m","-Djava.awt.headless=true","-cp",str(classes)+os.pathsep+str(original),
                         "NativeOracle",src,tree,burn,direct],direct/"oracle.log")
                (direct/"oracle.done").touch()
            if args.direct_only:
                continue
            actual = "ca" if release == "2.6.0" and mode == "keep" else mode
            native = args.work/f"native-{digest(args.jar)[:12]}-{name}-{burn}-{actual}"
            if not native.exists():
                checked(["java","-Xmx1000m","-jar",args.jar,"treeannotator","summarize","--trees",src,
                         "--burnin-percent",burn,"--heights",actual,"--out",native],
                        args.work/(native.name + ".log"))
            receipt["controls"].append(verify(direct,native,release,mode,name,actual))
    if not args.direct_only:
        receipt["jar_sha256"] = digest(args.jar)
        receipt["scope"] = "Public primate mtDNA posteriors, including Homo sapiens. All native clade occurrences, conditional summaries, log scores, target topologies, available height annotations and branch lengths checked against the actual BEAST2 release."
        receipt["legacy_CA_annotations"] = "With nonzero burn-in, BEAST 2.6.0 includes unused zero-initialized burn-in slots in its CAheight metadata. Its selected branch lengths still use retained trees only. Comparisons test native CA values against independent retained-node heights, then the original 2.6.0 metadata against those draws plus the unused zeros. Version 2.6.7 uses retained draws for both."
        receipt["legacy_keep"] = "The v2.6.0 argument keep runs CA with its original CLI. Native keep matches the later repaired v2.6.7 CLI."
        args.output.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__ == "__main__":
    main()
