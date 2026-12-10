"""Compare the packaged native operations with independently produced original R tables."""
import argparse
import csv
import hashlib
import json
import subprocess
from collections import Counter
from pathlib import Path


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(a, b):
    with a.open(newline="") as left, b.open(newline="") as right:
        lhs, rhs = (csv.DictReader(f, delimiter="\t") for f in (left, right))
        assert lhs.fieldnames == rhs.fieldnames, (lhs.fieldnames, rhs.fieldnames)
        count = 0
        for count, (x, y) in enumerate(zip(lhs, rhs, strict=True), 1):
            for key, val in x.items():
                assert val == y[key], (a.name, count, key, repr(val)[:200], repr(y[key])[:200])
    return {"rows": count, "columns": len(lhs.fieldnames), "ordered_fields_equal": True}


def main():
    parser = argparse.ArgumentParser()
    for name in ("catalog", "ensdb", "jar", "reference", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir()
    fixed = ["java", "-Xmx2g", "-jar", str(args.jar), "annotationhub"]

    def call(op, name, flags):
        folder = args.out / name
        with (args.out / "runs.log").open("a") as log:
            subprocess.run([*fixed, op, *map(str, flags), "--out", str(folder)],
                           check=True, stdout=log, stderr=log)
        return folder

    author = ["Ensembl 99 EnsDb", "Homo sapiens"]
    designs = {
        "all": ([], []), "author": (author, []),
        "two-releases": (["Ensembl (98|99) EnsDb", "Homo sapiens"], []),
        "case-empty": (["ensembl 99 ensdb", "hoMO saPIens"], ["--ignore-case", "false"]),
        "either": (["Ensembl 99 EnsDb", "^Human triad$"], ["--match", "any"]),
        "id-only": (["^AH78783$"], []),
        "attribute-filter": ([], ["--species","Homo sapiens","--genome","GRCh38","--rdataclass","EnsDb"]),
        "literal-na": ([], ["--genome","NA"]),
        "before-added": (author, ["--snapshot","2019-10-28"]),
    }
    cases = {}
    for name, (terms, opts) in designs.items():
        flags = ["--catalog", args.catalog, "--bioc-version", "3.10", *opts]
        if terms:
            patterns = args.out / (name + ".terms.txt")
            patterns.write_text("\n".join(terms) + "\n")
            flags.extend(["--patterns", patterns])
        folder = call("query", name, flags)
        expected = args.reference / (name + ".tsv")
        result = check(expected, folder / "metadata.tsv")
        with expected.open(newline="") as f, (folder / "resources.tsv").open(newline="") as g:
            small = csv.DictReader(g, delimiter="\t")
            for x, y in zip(csv.DictReader(f, delimiter="\t"), small, strict=True):
                assert all(x[k] == v for k, v in y.items())
        result["summary_columns"] = len(small.fieldnames)
        cases[name] = result
    assert cases["all"]["rows"] == 48092 and cases["author"]["rows"] == 1
    assert cases["before-added"]["rows"] == 0
    with (args.out / "author/resources.tsv").open() as f:
        assert next(csv.DictReader(f,delimiter="\t"))["id"] == "AH78783"
    for design, flags in [("author", []), ("bare", ["--id-column", "tx_id"])]:
        folder = call("tx2gene", design + "-mapping", ["--ensdb", args.ensdb, *flags])
        cases[design+"-mapping"] = check(args.reference / (design+"-tx2gene.tsv"), folder / "author-tx2gene.tsv")
        with (folder/"author-tx2gene.tsv").open() as a, (folder/"tx2gene.tsv").open() as b:
            x, y = (csv.reader(f,delimiter="\t") for f in (a,b))
            next(x)
            assert next(y) == ["transcript","gene"]
            assert all(l == r for l, r in zip(x,y,strict=True))
    with (args.reference/"author-tx2gene.tsv").open(newline="") as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    idx = (200004,1,3,200004)
    wanted = [rows[i]["tx_id_version"] for i in idx] + [rows[0]["tx_id_version"].split(".")[0], "UNMAPPED"]
    ids = args.out / "asked-ids.txt"
    ids.write_text("\n".join(wanted)+"\n")
    chosen = call("tx2gene","selected",["--ensdb",args.ensdb,"--ids",ids])
    with (chosen/"matches.tsv").open() as f:
        matches = list(csv.DictReader(f,delimiter="\t"))
    assert [x["transcript"] for x in matches] == wanted
    assert [x["row"] for x in matches] == list(map(str,range(1,7)))
    assert [x["gene"] for x in matches] == [rows[i]["gene_id"] for i in idx]+["",""]
    assert [x["status"] for x in matches] == ["matched"]*4 + ["unmatched"]*2
    with (chosen/"author-tx2gene.tsv").open() as f:
        assert list(csv.DictReader(f,delimiter="\t")) == [rows[i] for i in sorted(set(idx))]
    assert (chosen/"WARNINGS.md").exists()
    genes = len({r["gene_id"] for r in rows})
    assert (len(rows), genes) == (250641,67998)
    report = {"status":"PASS","jar_sha256":sha(args.jar),"catalog_sha256":sha(args.catalog),
              "ensdb_sha256":sha(args.ensdb),"resource":"AH78783",
              "source_versions":(args.reference/"versions.txt").read_text().splitlines(),
              "comparisons":cases,"id_query_status":dict(Counter(x["status"] for x in matches)),
              "selected_distinct_mapped":len(set(idx)),"selected_order_exact":True,
              "human_transcripts":len(rows),"unique_genes":genes,"default_id_column":"tx_id_version",
              "source_selection":"transcripts(edb, return.type='DataFrame')[,c(9,7)]"}
    (args.out/"NATIVE-QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__ == "__main__":
    main()
