# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the existing P011 figure replay and remeasure its deposit using the standard library."""
import argparse
from bisect import bisect_left
import csv
from hashlib import sha256
import io
import json
from itertools import accumulate
from math import isclose
from pathlib import Path
import subprocess
import sys
import tarfile

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[2] / "tools/literature/destruct"
EVIDENCE = {
    "FIGURE-ADAPTER-VALIDATION":"842118ee6429eb03a1831540707c2b2a3cded1bb3b0f082e7c5b6d73da1f4ecc",
    "STUDY-AUTHOR-REPLAY":"04ece3b264a2b3f814f2a597ca60edf3feddb5d0af4904dd34529a040b0e71cd",
    "COMPANION-TOOLS":"e36b6d81e382806b2c66763426590986271202c6a8b9e866f91eccd398b5e209",
    "STUDY-STATISTICS":"ea87e5af16bf08edb4eff37cb99c8ececa58c8b82ae6ee2d5f6182fdc33d4668",
}
PACKAGES = {"pyranges":"0.0.129", "statannotations":"0.7.2"}


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(b):
    return sha256(b).hexdigest()


def evidence(name):
    raw = (HERE/(name+".json")).read_bytes()
    check(digest(raw)==EVIDENCE[name],"Restore pinned "+name)
    return json.loads(raw)


def failures(work, adapter):
    result = {}
    for name,code,hint in (("missing",3,"Restore"),("corrupt",2,"SHA-256")):
        archive = work/(name+".tar.gz")
        if code==2:
            archive.write_bytes(b"Incorrect archive")
        out = work/name
        run = subprocess.run([sys.executable,"-B",adapter,"--archive",archive,"--out",out],
                             capture_output=True,timeout=60,cwd=work)
        warning = (out/"WARNINGS.md").read_text(encoding="utf8")
        tag = "SKIP3" if code==3 else "FAIL2"
        check(run.returncode==code and tag.encode() in run.stderr and tag in warning and hint in warning,
              "Unexpected "+name+" diagnostic")
        check({x.name for x in out.iterdir()}=={"WARNINGS.md"},"Unexpected failed-run products")
        result[name] = code
    return result


def interval_reference(bed, calls, chromosomes):
    # Integral of repeat depth up to x is sum(max(0, x-start)) - sum(max(0, x-end)).
    # Integrate across each same-chromosome prediction, preserving overlapping BED rows.
    endpoints = {chrom:([],[]) for chrom in chromosomes}
    for line in bed.decode().splitlines():
        chrom,left,right = line.split("\t")[:3]
        if chrom[3:] in endpoints:
            a,b = endpoints[chrom[3:]]
            a.append(int(left))
            b.append(int(right))

    def ramp(points):
        points.sort()
        sums = list(accumulate(points,initial=0))

        def at(x):
            n = bisect_left(points,x)
            return x*n-sums[n]
        return at

    data = {key:(ramp(a),ramp(b)) for key,(a,b) in endpoints.items()}
    same = hits = bases = canonical = 0
    for r in csv.DictReader(io.StringIO(calls.decode()),delimiter="\t"):
        c1,c2 = r["chromosome_1"],r["chromosome_2"]
        if c1 not in chromosomes or c2 not in chromosomes:
            continue
        canonical += 1
        if c1!=c2:
            continue
        same += 1
        left,right = sorted([int(r["position_1"]),int(r["position_2"])])
        start,end = data[c1]
        overlap = start(right)-end(right)-start(left)+end(left)
        check(overlap>=0,"Invalid TA overlap")
        hits += overlap>0
        bases += overlap
    check((canonical,same,hits,bases)==(192013,139560,6420,377653325),"Unexpected TA reference")
    return {"canonical":canonical,"intrachromosomal":same,"positive_predictions":hits,
            "sum_bases_with_multiplicity":bases}


def audit(archive, work):
    validation = evidence("FIGURE-ADAPTER-VALIDATION")
    replay = evidence("STUDY-AUTHOR-REPLAY")
    catalog = evidence("COMPANION-TOOLS")
    stats = evidence("STUDY-STATISTICS")
    check(validation["status"]==replay["status"]==stats["status"]=="PASS","Original evidence status")
    check(replay["study"]==catalog["paper_id"]=="P011","Study mismatch")
    check(validation["environment"]==replay["environment"],"Inconsistent environments")
    check(validation["exit_codes"]["completed"]==0 and validation["checked_cases"][0]["exit_code"]==0,
          "Missing adapter success evidence")
    scripts = {}
    for name,key in (("run_study_figures","adapter"),("study_replay","verifier"),("study_counts","counts_reader")):
        path = TOOLS/(name+".py")
        scripts[path.name] = digest(path.read_bytes())
        check(scripts[path.name]==validation[key+"_sha256"],"Adapter source mismatch for "+name)

    # Only the hash-checked project readers are imported. No archive code runs.
    sys.path.insert(0,str(TOOLS))
    from study_replay import quantitative_content, EXPECTED_VERSIONS
    from study_counts import PREFIX, CANONICAL
    check(EXPECTED_VERSIONS==validation["environment"],"P011 version pin mismatch")
    source = catalog["source_release"]
    archive_digest = digest(archive.read_bytes())
    check(archive_digest==source["archive_sha256"]==validation["archive_sha256"]==replay["archive_sha256"],
          "Restore the original Zenodo mmej-ecdna.tar.gz")
    verified = {}
    with tarfile.open(archive,"r:gz") as release:
        def raw(relative):
            entry = release.getmember(PREFIX+relative)
            check(entry.isfile(),relative)
            with release.extractfile(entry) as f:
                return f.read()

        inputs = replay["input_sha256"]
        check(len(inputs)==5 and inputs==validation["unmodified_author_inputs_sha256"],"Replay inputs")
        for name,expected in inputs.items():
            check(digest(raw(name))==expected,"Changed author input "+name)
        script = raw("scripts/make_figures.py")
        check(digest(script)==validation["author_script_sha256"]==source["sha256"],"Author script")
        lines = script.splitlines(keepends=True)
        for row in catalog["direct_tools"]:
            tool = row["id"]
            if tool not in PACKAGES:
                continue
            version = row["tested_version"]
            check(version==PACKAGES[tool]==EXPECTED_VERSIONS[tool],tool+" version")
            check(lines[row["version_line"]-1].decode().lower().split()==[tool,version],tool+" declaration")
            spans = {}
            for spec in row["source_spans"]:
                lo,hi = spec["first_line"],spec["last_line"]
                code = b"".join(lines[lo-1:hi])
                check(digest(code)==spec["sha256"],tool+" changed source span")
                spans[f"{lo}-{hi}"] = digest(code)
            check(len(spans)==5,tool+" missing evidence")
            verified[tool] = {"version":version,"span_sha256":spans}
        check(set(verified)==set(PACKAGES),"Missing companion entry")
        check(b"sv_ranges.intersect(ta_ranges)" in lines[110] and
              b"_annotate_ta_overlap(" in lines[93] and b"load_destruct_breakpoints(" in lines[570],
              "TA intersection call chain")
        for first in (354,482,522,544):
            block = b"".join(lines[first-1:first+4])
            check(all(token in block for token in (b"Annotator(",b"test='Mann-Whitney'",b"annot.apply_test()",
                                                    b"annot.annotate()")),"Missing test and annotation")
        products = replay["products"]
        check(set(products)==set(validation["products_sha256"]) and len(products)==7,"Figure inventory")
        for name,pins in products.items():
            check(digest(raw("figures/"+name))==pins["deposited_sha256"],"Changed figure "+name)
        measured = quantitative_content(release)
        check(measured==validation["matched_svg_quantities"]==replay["matched_svg_quantities"] and
              len(measured)==6,"SVG quantities differ")
        interval = interval_reference(raw("data/TA_repeats_hg19.bed"),
                                      raw("data/COLO320DM__destruct_breakpoints.tsv"),CANONICAL)

    def label(p):
        return next(s for t,s in [(1e-4,"****"),(1e-3,"***"),(.01,"**"),(.05,"*"),(1,"ns")] if p<=t)

    tests = stats["tests"]
    annotations = measured["deletions_fragile_overlap.svg"]["annotations"]
    for name,test in tests.items():
        check(test["u_baseline"]==test["upstream_u"] and
              isclose(test["two_sided_p"],test["upstream_two_sided_p"],rel_tol=1e-12),name)
    check([label(tests[k]["upstream_two_sided_p"]) for k in
           ("2month_DMSO","1month_sgFANCM","2month_RP2119")]==annotations==["ns","****","***"],
          "Two-sided annotation mismatch")
    return {"study":"P011","scope":"prior pinned author replay, fresh deposited output and error checks",
            "fresh_author_execution":False,"archive_sha256":archive_digest,"script_sha256":digest(script),
            "evidence_sha256":EVIDENCE,"adapter_files_sha256":scripts,"companions":verified,
            "deposited_figures":len(products),"matched_svg_quantities":measured,
            "ta_independent_reference_only":interval,
            "probe_exits":failures(work,TOOLS/"run_study_figures.py")}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive","work","receipt"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    check(not args.receipt.exists(),"Choose a new receipt")
    args.work.mkdir(parents=True)
    report = audit(args.archive.resolve(),args.work.resolve())
    report["verifier_sha256"] = digest(Path(__file__).read_bytes())
    with args.receipt.open("x",encoding="utf8",newline="\n") as f:
        json.dump(report,f,indent=2,sort_keys=True)
        f.write("\n")
    print("PASS. Prior PyRanges and statannotations replay verified against deposited evidence. "
          "Current probes observed SKIP3 and FAIL2. No new author execution.")
