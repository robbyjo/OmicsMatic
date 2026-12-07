"""Compare 0.0.2 MCMC, tree and extract operations through the normal Java entry point."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import time
import xml.etree.ElementTree as ET

from original_data_compare import PREFIX, SOURCE, digest, partition, table
from original_deposited_chain import summary


def run(command, work, name):
    start = time.monotonic()
    with (work / (name + ".log")).open("x") as stream:
        subprocess.run([str(x) for x in command], cwd=work, check=True,
                       stdout=stream, stderr=subprocess.STDOUT)
    return round(time.monotonic() - start, 3)


def compare_xml(direct, packaged, names, require_tree):
    a, b = ET.parse(direct).getroot(), ET.parse(packaged).getroot()
    text_header = lambda e: {x.tag: x.text for x in e.find("header")
                             if x.tag not in ("datafilename", "mcmcfilename")}
    assert text_header(a) == text_header(b)
    assert [x.tag for x in a] == [x.tag for x in b]
    assert a.findtext("comment") and b.findtext("comment")
    rows1, rows2 = a.findall("Iteration"), b.findall("Iteration")
    lookup = {name: i for i, name in enumerate(names)}
    fieldcount = 0
    sizes = []
    for x, y in zip(rows1, rows2, strict=True):
        assert [(c.tag, c.text) for c in x] == [(c.tag, c.text) for c in y]
        groups = partition(x, lookup)
        sizes.append(len(groups))
        assert x.findtext("K") == str(len(groups))
        fieldcount += len(x)
    out = {"individuals": len(names), "iterations": len(rows1),
           "ordered_iteration_fields_identical": fieldcount, "settings": text_header(a),
           "minimum_K": min(sizes), "maximum_K": max(sizes),
           "first_number": int(rows1[0].findtext("Number")), "last_number": int(rows1[-1].findtext("Number")),
           "all_populations_and_floating_fields_exact": True}
    if require_tree:
        tr = a.findtext("Tree")
        assert tr and tr == b.findtext("Tree")
        leaves = re.findall(r"(?:\(|,)([^():;,\s]+)(?=[:),;])", tr)
        assert sorted(leaves) == sorted(names)
        out.update(tree_tips=len(leaves), newick_chars=len(tr), complete_newick_exact=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--runtime-dir", type=Path, required=True)
    ap.add_argument("--jar", type=Path, required=True)
    ap.add_argument("--full-direct-xml", type=Path, help="Earlier exact same-runtime 200,000-iteration output")
    ap.add_argument("--work", type=Path, required=True)
    a = ap.parse_args()
    work = a.work.resolve()
    work.mkdir(mode=0o700)
    refs = a.inputs.resolve()
    assert all(digest(refs / (PREFIX + key)) == h for key, h in SOURCE.items())
    count = refs / (PREFIX + "chunkcounts.out")
    _, names, _ = table(count, " ", comment=True)
    exe = a.runtime_dir.resolve() / "bin/finestructure"
    version = subprocess.check_output([str(exe), "-V"], text=True).strip()
    assert version.startswith("finestructure 0.0.2 ")
    head = ["java", "-jar", a.jar.resolve(), "finestructure"]
    common = ["--release", "0.0.2", "--runtime-dir", a.runtime_dir.resolve(), "--counts", count]
    stats = {"runtime": version, "binary_sha256": digest(exe), "jar_sha256": digest(a.jar)}
    direct_mcmc, direct_tree = (work / k for k in ("direct.mcmc.xml", "direct.tree.xml"))
    tm = run([exe, "-X", "-Y", "-m", "oMCMC", "-s", "19", "-x", "600", "-y", "1200", "-z", "30",
              count, direct_mcmc], work, "direct-mcmc")
    pm = run(head + ["mcmc-original", *common, "--seed", "19", "--burnin", "600", "--iterations", "1200",
                     "--thin", "30", "--out", "pack-mcmc"], work, "packaged-mcmc")
    pkg_mcmc = work / "pack-mcmc/mcmc.xml"
    stats["bounded_mcmc"] = dict(**compare_xml(direct_mcmc, pkg_mcmc, names, False),
                                 direct_seconds=tm, packaged_seconds=pm)
    tt = run([exe, "-X", "-Y", "-m", "T", "-s", "19", "-x", "100", "-t", "1500", count,
              direct_mcmc, direct_tree], work, "direct-tree")
    pt = run(head + ["tree-original", *common, "--seed", "19", "--iterations", "100", "--comparisons", "1500",
                     "--mcmc", pkg_mcmc, "--out", "pack-tree"], work, "packaged-tree")
    stats["bounded_tree"] = dict(**compare_xml(direct_tree, work / "pack-tree/tree.xml", names, True),
                                 direct_seconds=tt, packaged_seconds=pt)
    for operation, argument, src, filename in [
            ("meancoincidence", "coincidence", "mcmc.xml", "meancoincidence.csv"),
            ("X2", "copying", "tree.xml", "X2.csv")]:
        state = refs / (PREFIX + src)
        direct = work / ("direct-" + filename)
        dt = run([exe, "-X", "-Y", "-e", operation, count, state, direct], work, "direct-" + operation)
        output = work / ("pack-" + operation)
        pt = run(head + ["extract-original", *common, "--state", state, "--extract", argument, "--out", output],
                 work, "packaged-" + operation)
        pkg = output / filename
        assert pkg.read_bytes() == direct.read_bytes()
        _, axis, _ = table(pkg, ",")
        stats[operation] = {"matrix_cells": len(axis)**2, "complete_original_csv_byte_identical": True,
                            "sha256": digest(pkg), "direct_seconds": dt, "packaged_seconds": pt}
    if a.full_direct_xml:
        fulltime = run(head + ["mcmc-original", *common, "--seed", "1", "--burnin", "100000",
                               "--iterations", "100000", "--thin", "100", "--out", "pack-full"],
                       work, "packaged-full")
        full = work / "pack-full/mcmc.xml"
        stats["whole_historical_schedule"] = dict(**compare_xml(a.full_direct_xml, full, names, False),
                                                   packaged_seconds=fulltime)
        stats["historical_deposit_comparison"] = summary(refs, a.full_direct_xml)
    stats["status"] = "PASS"
    (work / "comparison.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
