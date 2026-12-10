#!/usr/bin/env python3
"""Compare the public SnapATAC link outputs before and after sharing its existing glm implementation."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--prior-source", type=Path, required=True,
                        help="Pre-refactor SnapAtacBinomial.java from base 5f2430dd9f2975f809ac4f18e9b44551f8956984")
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    assert sha(a.prior_source) == "b2ff19ac39fc8ff60772eccafe7019dda0d315f5d0933b1560aa30f513cca5e1"
    a.out.mkdir()
    classes = a.out/"prior-class"
    classes.mkdir()
    subprocess.run(["javac","-cp",str(a.jar),"-d",str(classes),str(a.prior_source)],check=True)
    genes = ["up","down","alias"]
    expression = ["cell\t"+"\t".join(genes)]
    cells = [f"c{i+1}" for i in range(24)]
    for i, name in enumerate(cells):
        expression.append(f"{name}\t{i%7}\t{6-i%7}\t1")
    inputs = {"features":"feature\tchromosome\tstart\tend\tstrand\nf1\tchr1\t12\t15\t*\nf2\tchr1\t14\t20\t*\n",
              "cells":"cell\n"+"\n".join(cells)+"\n","expression":"\n".join(expression)+"\n",
              "windows":"gene\tchromosome\tstart\tend\tstrand\n"+"".join(f"{g}\tchr1\t10\t30\t+\n" for g in genes[:2])}
    pairs = [(1,i+1) for i in range(24) if i%7 >= 3 or i == 0] + [(2,i+1) for i in range(24) if i%7 < 3 or i == 6]
    inputs["matrix"] = "%%MatrixMarket matrix coordinate integer general\n2 24 "+str(len(pairs))+"\n"+\
        "".join(f"{r} {c} 1\n" for r,c in pairs)
    opts = []
    for name, content in inputs.items():
        source = a.out/(name+".tsv" if name != "matrix" else "input.mtx")
        source.write_text(content)
        opts.extend(["--"+name, str(source)])
    for name,cp in [("baseline",str(classes)+":"+str(a.jar)),("shared",str(a.jar))]:
        subprocess.run(["java","-cp",cp,"org.jlinalg.cli.JLinAlgCli","snapatac","links",*opts,
                        "--out",str(a.out/name)],check=True)
    # The previous public command fails the whole transaction on an aliased predictor.
    alias_window = a.out/"alias-window.tsv"
    alias_window.write_text("gene\tchromosome\tstart\tend\tstrand\nalias\tchr1\t10\t30\t+\n")
    alias_opts = opts.copy()
    alias_opts[alias_opts.index("--windows")+1] = str(alias_window)
    for name,cp in [("alias-baseline",str(classes)+":"+str(a.jar)),("alias-shared",str(a.jar))]:
        ret = subprocess.run(["java","-cp",cp,"org.jlinalg.cli.JLinAlgCli","snapatac","links",*alias_opts,
                              "--out",str(a.out/name)])
        assert ret.returncode == 2 and not (a.out/name/"links.tsv").exists()
    alias_warning = a.out/"alias-baseline"/"WARNINGS.md"
    assert sha(alias_warning) == sha(a.out/"alias-shared"/"WARNINGS.md")
    previous, current = a.out/"baseline", a.out/"shared"
    comparable = {}
    for f in sorted(previous.iterdir()):
        if f.is_file() and (f.suffix == ".tsv" or f.name == "WARNINGS.md"):
            assert sha(current/f.name) == sha(f), f.name
            comparable[f.name] = {"sha256":sha(f),"bytes":f.stat().st_size}
    assert "links.tsv" in comparable and len((current/"links.tsv").read_text().splitlines()) > 1
    report = {"status":"PASS","jar_sha256":sha(a.jar),"prior_revision":"5f2430dd9f2975f809ac4f18e9b44551f8956984",
              "prior_source_sha256":sha(a.prior_source),"cells":len(cells),"genes":genes,
              "compared_source":"Pre-refactor SnapAtacBinomial bytecode takes first place on baseline classpath; "
                                "all other classes and CLI arguments are identical.",
              "identical_aliased_failure_warning_sha256":sha(alias_warning),"identical_outputs":comparable}
    dest = a.out/"SNAPATAC-COMPATIBILITY.json"
    dest.write_text(json.dumps(report,indent=2)+"\n")
    print(sha(dest),dest)


if __name__ == "__main__":
    main()
