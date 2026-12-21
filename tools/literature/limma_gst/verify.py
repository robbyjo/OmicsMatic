# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline R015 checks with the two cited limma versions, public atlas and gene table."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter

HERE = Path(__file__).resolve().parent
BOOK = "41588_2026_2646_MOESM4_ESM.xlsx"


def require(valid, message):
    if not valid:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(cmd, work, expected=0):
    env = dict(os.environ, LC_ALL="C", LANGUAGE="C")
    p = subprocess.run(cmd, cwd=work, env=env, capture_output=True, timeout=720)
    if p.returncode != expected:
        raise RuntimeError(f"{Path(cmd[0]).name} returned {p.returncode}. "
                           f"{p.stderr[-800:]!r} {p.stdout[-340:]!r}")
    if cmd[1] == "--vanilla" and p.stderr.strip():
        raise RuntimeError(f"Review R diagnostics before use. {p.stderr[-800:]!r}")
    return p.stdout.decode().strip()


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sheet(path, index):
    with zipfile.ZipFile(path) as z:
        strings = ["".join(t.text or "" for t in n.findall(".//{*}t"))
                   for n in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        xml = ET.fromstring(z.read(f"xl/worksheets/sheet{index}.xml"))
        for row in xml.findall(".//{*}row"):
            fields = {}
            for cell in row.findall("{*}c"):
                column = re.sub(r"[0-9]+", "", cell.get("r"))
                value = cell.findtext("{*}v")
                if cell.get("t") == "s":
                    value = strings[int(value)]
                fields[column] = value
            yield int(row.get("r")), fields


def prepare(refs, folder, rscript):
    article = ET.parse(refs / "PMC13364706.1.xml")
    paragraphs = ["".join(p.itertext()) for p in article.iter("p")]
    require(any("mean-rank" in p and "limma" in p and "3.46" in p for p in paragraphs),
            "Check the R015 Methods version")
    info = dict(sheet(refs / BOOK, 9))
    require(info[38]["B"] == "limma (v3.63.13)", "Check supplementary Table 9 B38")
    groups = Counter()
    with (folder / "reported.tsv").open("x", encoding="utf-8", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(["tissue", "set_id", "feature_id", "workbook_row", "adjusted_beta"])
        records = list(sheet(refs / BOOK, 7))
        header = records[3][1]
        require([header[k] for k in "ABD"] == ["Gene Name", "Tissue", "Adjusted Beta"], "Check table 7 header")
        for line, r in records[4:]:
            gene, tissue = r["A"], r["B"]
            beta = float(r["D"])
            require(math.isfinite(beta) and beta != 0 and float(r["F"]) >= 2, "Check coTWAS associations")
            key = tissue + ("_pos" if beta > 0 else "_neg")
            out.writerow([tissue, key, gene, line, r["D"]])
            groups[key] += 1
    require(len(groups) == 12 and sum(groups.values()) == 1162, "Check signed tissue groups")
    run([rscript, "--vanilla", HERE / "prepare.R", refs / "ctd_DRONC_human.rda", folder], folder)
    used = rows(folder / "subtypes/gene-sets.tsv")
    missed = rows(folder / "subtypes/unmatched.tsv")
    require(len(used) + len(missed) == 1162 and len(used) == 672, "Check literal atlas matches")
    require(used == rows(folder / "broad/gene-sets.tsv") and
            missed == rows(folder / "broad/unmatched.tsv"), "Atlas levels disagree on eligibility")
    return dict(reported=groups, matched=Counter(r["set_id"] for r in used),
                unmatched=Counter(r["set_id"] for r in missed),
                matched_unique=len({r["feature_id"] for r in used}),
                reported_unique=len({r["feature_id"] for r in rows(folder / "reported.tsv")}),
                unmatched_sha256=sha(folder / "subtypes/unmatched.tsv"))


def engines(manifest, refs, folder):
    sources = []
    for version, members in manifest["release_versions"].items():
        root = folder / version
        root.mkdir()
        sources.append(root)
        with tarfile.open(refs / f"limma-{version}.tar.gz") as archive:
            for name, expected in members.items():
                entry, = [e for e in archive if e.isfile() and e.name.split("/", 1)[-1] == name]
                data = archive.extractfile(entry).read()
                require(hashlib.sha256(data).hexdigest() == expected, "Changed limma member " + name)
                if name == "DESCRIPTION":
                    require(f"Version: {version}" in data.decode().splitlines(), "Check release")
                if name.startswith("R/"):
                    (root / Path(name).name).write_bytes(data)
    require(len(sources) == 2, "Expected both package versions")
    for name in ("geneset-wilcox.R", "rankSumTestWithCorrelation.R"):
        require(sha(sources[0] / name) == sha(sources[1] / name), "Different limma implementations")
    return sources


def synthetic(folder):
    folder.mkdir()
    with (folder / "statistics.tsv").open("x", encoding="utf-8") as f:
        f.write("feature_id\tsigned\ttied\n")
        for i in range(1, 1201):
            f.write(f"G{i}\t{i-600}\t{i%15-7}\n")
    with (folder / "gene-sets.tsv").open("x", encoding="utf-8") as f:
        f.write("set_id\tfeature_id\n")
        for label, indices in [("high",range(601,1201)),("low",range(1,601)),
                               ("single",[5]),("balanced",[1,1200]),("middle",range(572,630))]:
            for i in indices:
                f.write(f"{label}\tG{i}\n")


def compare(folder, java, jar, rscript, sources, mode="rank", alt="mixed", kind="auto", family="set"):
    options = ["--method", mode, "--alternative", alt, "--type", kind, "--family", family]
    if mode == "simulation":
        options.extend(["--seed","73","--nsim","149"])
    if mode == "correlated":
        options.extend(["--correlation","0.2","--df","7"])
    run([java,"-jar",jar,"limma-tools","gene-set","--statistics","statistics.tsv",
         "--gene-sets","gene-sets.tsv","--out","out",*options], folder)
    result = folder / "out/results.tsv"
    tests = {}
    for src in sources:
        report = run([rscript,"--vanilla",HERE / "compare.R",folder,src,mode,alt,kind,family,
                      "73","149","0.2","7"], folder)
        count, checks, first, second, above = report.split("\t")
        tests[src.name] = dict(rows=int(count), numeric_checks=int(checks), max_abs_error=float(first),
                               max_log_error=float(second), above_one=int(above))
    require(len(set(str(r) for r in tests.values())) == 1, "Different source results")
    return dict(method=mode, alternative=alt, family=family, versions=tests, sha256=sha(result),
                inputs={f:sha(folder/f) for f in ("statistics.tsv","gene-sets.tsv")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ["refs", "work", "jar"]:
        parser.add_argument("--"+opt, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    refs, folder, jar = (v.resolve() for v in (args.refs, args.work, args.jar))
    require(jar.is_file(), "Supply a packaged JAR")
    meta = json.loads((HERE / "references.json").read_text(encoding="utf-8"))
    for k, v in meta["sources"].items():
        require(sha(refs / k) == v["sha256"], "Check source " + k)
    folder.mkdir(parents=True)
    sources = engines(meta, refs, folder)
    panel = prepare(refs, folder, args.rscript)
    checks = {}
    positives = {}
    for name in ["broad","subtypes"]:
        dest = folder / name
        checks[name] = compare(dest,args.java,jar,args.rscript,sources)
        table = rows(dest / "out/results.tsv")
        require(len(table) == (120 if name == "broad" else 180), "Check tissue-by-direction counts")
        require(all(r["status"] == "OK" for r in table), "Check study test coverage")
        positives[name] = {r["set_id"] + "/" + r["statistic_id"]: float(r["bh"])
                           for r in table if float(r["bh"]) < meta["figure22"]["threshold"]}
        print(name, len(table), positives[name], flush=True)
    expected = {s + "/" + cell for s, cells in meta["figure22"]["panels"].items() for cell in cells}
    displayed = {k for k in positives["subtypes"] if k.split("/")[0] in meta["figure22"]["panels"]}
    require(displayed == expected, "Recheck the Figure 22 comparison and exact atlas version")
    for mode, directions, family in [("rank", ["mixed","up","down","either"],"column"),
                                     ("simulation",["mixed","either","down","up"],"all"),
                                     ("correlated",["either","up","down"],"set")]:
        for alt in directions:
            name = mode + "-" + alt
            dest = folder / name
            synthetic(dest)
            checks[name] = compare(dest,args.java,jar,args.rscript,sources,mode,alt,"t",family)
    for code, panelname, extra in [(3,"absent",[]),(2,"broad",["--alternative","up"])]:
        dest = folder / f"failure-{code}"
        run([args.java,"-jar",jar,"limma-tools","gene-set","--statistics",folder/panelname/"statistics.tsv",
             "--gene-sets",folder/"broad/gene-sets.tsv","--out",dest,*extra],folder,code)
        require(("SKIP3" if code==3 else "FAIL2") in (dest/"WARNINGS.md").read_text(encoding="utf-8")
                and not (dest/"results.tsv").exists(), "Check failure handling")
    results = dict(jar_sha256=sha(jar), panel=panel, checks=checks, positive=positives, negative=[3,2],
                   figure22_labels=sorted(expected), sources=meta["sources"], versions=list(meta["release_versions"]),
                   scope="Figure labels only. Public reanalysis with literal matches, a full atlas universe and BH within each region and sign.")
    (folder / "comparison.json").write_text(json.dumps(results,indent=2,sort_keys=True)+"\n", encoding="utf-8")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as e:
        print(f"SKIP3. Restore {e.filename} and retry in a new directory.", file=sys.stderr)
        sys.exit(3)
    except Exception as e:
        print(f"FAIL2. {e}. Check inputs and versions and retry in a new directory.", file=sys.stderr)
        sys.exit(2)
