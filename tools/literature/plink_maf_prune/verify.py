#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare ordered filter and LD partitions with direct PLINK executions on public and simulated panels."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path
from reference import HERE, audit, check, controls, counts, expected, identity, read

RESOURCES = HERE.parents[2] / "src/test/resources/org/jlinalg/genetics/plink-pruning"


def run(args):
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    source = args.source.resolve()
    pins = json.loads((HERE.parents[2] / "docs/literature/meta-ld/REFERENCES.json").read_text(encoding="utf-8"))
    for file in ("panel.bed","panel.fam","panel.bim","groups.tsv"):
        check(hashlib.sha256((source / file).read_bytes()).hexdigest() == pins["source_files"][file], file)
    binaries = {"plink1":args.plink1.resolve(), "plink2":args.plink2.resolve()}
    java = [args.java, "-jar", args.jar.resolve(), "plink-tools", "--task", "prune"]
    controls(root)
    report = {"public_panel":{}, "controls":{}, "adapters":{}}

    def invoke(cmd, code=0):
        result = subprocess.run(cmd, cwd=root, capture_output=True)
        check(result.returncode == code, (result.returncode, cmd, result.stderr[-400:]))

    def partition(prefix, folder):
        return {k:(folder / (prefix + "." + k)).read_text().splitlines() for k in ("in", "out")}

    def compare(name, prefix, cutoff, window, r2, step=1, strict=False, keep=None, extract=None,
                engine="native", order="backward", sample_table=None):
        n, data = counts(prefix, keep, extract)
        passed = expected(data, cutoff, strict)
        if name == "rare":
            # With one A1 copy in 1000 founders, A2 complement rounding can be below PLINK's tolerance.
            check(passed[:2] == ["V0", "V1"], "exact count boundary")
            passed.remove("V0")
        direct = [binaries["plink1" if engine == "plink1" else "plink2"], "--bfile", prefix,
                  "--autosome", "--threads", "1", "--memory", "768", "--out", name]
        if keep:
            direct += ["--keep", keep]
        if engine == "plink1":
            direct += ["--keep-allele-order", "--allow-no-sex"]
        else:
            direct += ["--indep-order", "1" if order == "legacy" else "2"]
        if strict:
            # No inclusive --maf can encode a strict paper threshold in general.
            mask = root / (name + ".strict")
            mask.write_text("".join(x+"\n" for x in passed))
            direct += ["--extract", mask]
        else:
            direct += ["--maf", cutoff]
            if extract:
                direct += ["--extract", extract]
        kb = window.endswith("kb")
        size = window[:-2] if kb else window
        direct += ["--indep-pairwise", window] + ([] if kb and engine != "plink1" else [str(step)]) + [r2]
        invoke(direct)
        upstream = partition(name+".prune", root)
        check(set(upstream["in"]).isdisjoint(upstream["out"]) and
              set(upstream["in"]+upstream["out"]) == set(passed), name+" independent filter")
        dest = root / (name+"-result")
        argv = [*java,"--engine",engine,"--bfile",prefix,"--window-size",size,"--step-size",str(step),
                "--window-unit","kb" if kb else "variants","--pair-order",order,"--r2",r2,
                "--maf-gt" if strict else "--maf",cutoff,"--out",dest,"--no-config","--no-log"]
        if engine == "native":
            if keep:
                argv += ["--keep", keep]
            if extract:
                argv += ["--extract",extract]
        else:
            argv += ["--home",args.home.resolve(),"--samples",sample_table,"--genome-build","unspecified",
                     "--chromosome-scope","autosomes","--unresolved-alleles","error",
                     "--reference-population","founders","--minimum-reference-calls","3","--missing-genotypes","upstream"]
        invoke(argv)
        actual = partition("prune", dest)
        check(actual == upstream, name+" ordered prune lists")
        audit(dest, data, passed)
        if engine == "native":
            check([r["SNP"] for r in read(dest / "decisions.tsv")] == passed, "post-filter ledger")
        return dict(founders=n, selected=len(data), filtered=len(data)-len(passed),
                    partitions={k:identity(v) for k,v in actual.items()})

    groups = read(source / "groups.tsv")
    for group in ("AMR","EAS","EUR"):
        keep = root / (group+".keep")
        keep.write_text("".join(row["fid"]+" "+row["iid"]+"\n" for row in groups if row["group"] == group))
        for order in ("legacy","backward"):
            name = group+"-"+order
            report["public_panel"][name] = compare(name, source / "panel", "0.01", "1000kb", "0.1",
                                                    keep=keep, order=order)
    tests = report["controls"]
    for order in ("legacy","backward"):
        for strict in (True,False):
            key = ("strict" if strict else "inclusive")+"-"+order
            tests[key] = compare(key,root/"boundary/panel","0.005","4","0.4",2,strict,order=order)
        key = "P116-"+order
        tests[key] = compare(key,root/"large/panel","0.005","60000","0.4",6000,True,order=order)
    tests["R009"] = compare("R009",root/"subset/panel","0.01","1000kb","0.1",
                            keep=root/"subset/subset.keep",extract=root/"subset/selected.txt")
    tests["rare"] = compare("rare",root/"rare/panel","0.0005","1000kb","0.1")
    check(tests["R009"]["founders"] == 50000 and tests["R009"]["filtered"] == 2, "supplied 50k subset")
    keep = root / "fixture.keep"
    samples = RESOURCES / "samples.tsv"
    keep.write_text("".join(row["fid"]+" "+row["iid"]+"\n" for row in read(samples) if row["include"] == "yes"))
    for engine, order in [("plink1","legacy"),("plink2","backward"),("plink2","legacy")]:
        name = engine+"-"+order
        report["adapters"][name] = compare(name,RESOURCES/"known","0.25","20","0.2",5,
                                            engine=engine,order=order,keep=keep,sample_table=samples)
    for code, extra in [(3,["--keep","absent.keep"]), (2,["--maf-gt",".005"])]:
        dest = root / ("code"+str(code))
        invoke([*java,"--engine","native","--maf","0.01","--bfile",source/"panel","--window-unit","kb",
                "--window-size","1000","--r2","0.1",*extra,"--out",dest,"--no-log","--no-config"],code)
        check(("SKIP3" if code == 3 else "FAIL2") in (dest/"WARNINGS.md").read_text()
              and not any(dest.glob("prune.*")), "error controls")
    report["exit_checks"] = [3,2]
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar","source","out","plink1","plink2","home"):
        parser.add_argument("--"+key, type=Path, required=True)
    print(json.dumps(run(parser.parse_args()), indent=2, sort_keys=True))
