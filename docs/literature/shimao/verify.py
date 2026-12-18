#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare P071 human lineage labels and tree scores with independent calculations."""
import argparse
from collections import Counter
import csv
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t", quotechar=None, quoting=csv.QUOTE_NONE))


def topology(file, ids):
    # Read only the CLI's unrooted Newick subset with no distances or quoted names.
    text = file.read_text().strip()
    terms = re.findall(r"[A-Za-z0-9_.-]+|[(),;]", text)
    require("".join(terms)==text, "Unexpected notation")
    tokens = iter(terms)
    graph = {}

    def parse(root=False):
        a = next(tokens)
        if a != "(":
            require(a in ids and a not in graph, "Unexpected or repeated leaf")
            graph[a] = []
            return a
        key = len(graph)
        graph[key] = []
        for i in range(3 if root else 2):
            if i:
                require(next(tokens)==",", "Bad tree")
            child = parse()
            graph[child].append(key)
            graph[key].append(child)
        require(next(tokens)==")", "Bad tree")
        return key

    parse(True)
    require(next(tokens)==";" and next(tokens,None) is None, "Trailing content")
    require(ids=={k for k in graph if isinstance(k,str)}, "Missing leaves")
    return graph


def review(graph, labels, tips, groups, summary, name):
    # Conditional integer costs for all states on either side of each edge.
    # Distinct from the set arithmetic exercised by the Java tests.
    ids = set(labels)
    freq = Counter(x for x in labels.values() if x!=".")
    levels = sorted(freq)
    require(len(levels)>=2, "No contrasting labels")

    @lru_cache(None)
    def cost(v, parent):
        if v in ids:
            return [int(labels[v] not in (".",x)) for x in levels]
        children = [cost(u,v) for u in graph[v] if u!=parent]
        cap = [min(c)+1 for c in children]
        return [sum(min(a,b) for a,b in zip(col,cap)) for col in zip(*children)]

    by_id = {r["accession"]:r for r in tips}
    require(set(by_id)==ids and len(tips)==len(ids), "Wrong tip list")
    changes = min(cost(0,None))
    tested = ties = excess = 0
    for leaf, row in by_id.items():
        lab = labels[leaf]
        other = max(0,freq[lab]-1)
        v = cost(graph[leaf][0],leaf)
        best = min(c for x,c in zip(levels,v) if x!=lab or other)
        expected = [x for x,c in zip(levels,v) if c==best and (x!=lab or other)]
        require(row["label"]==lab and int(row["other_copies"])==other, "Label mismatch")
        require(row["optimal"]=="|".join(expected), "Masked label tie differs")
        require(row["penalty"]==(str(int(lab not in expected)) if other else "NA"), "Penalty differs")
        if other:
            tested += 1
            ties += len(expected)>1
            excess += lab not in expected
    cost.cache_clear()

    known = {x for x in ids if labels[x]!="."}
    sets = []

    def split(v,parent=None):
        result = {v} & known if v in ids else set().union(*(split(u,v) for u in graph[v] if u!=parent))
        if parent is not None:
            sets.append(result)
        return result

    require(split(0)==known and len(sets)==2*len(ids)-3, "Wrong split count")
    require([r["label"] for r in groups]==levels, "Group list differs")
    for r in groups:
        members = {x for x in ids if labels[x]==r["label"]}
        errors = [len(a ^ members) for a in sets]
        e = min(min(errors),len(known)-max(errors))

        def binary(v,parent):
            if v in ids:
                return int(v in members),int(v in known and v not in members)
            a=b=0
            for u in graph[v]:
                if u!=parent:
                    x,y = binary(u,v)
                    a += min(x,y+1)
                    b += min(y,x+1)
            return a,b

        require([int(r[k]) for k in ("size","changes","split_error")]==[len(members),min(binary(0,None)),e],
                "Group review differs")
    require([int(summary[k]) for k in ("known","groups","changes","testable","tied","extra_step")]==
            [len(known),len(levels),changes,tested,ties,excess], "Label summary differs")
    return dict(known=len(known), groups=len(levels), changes=changes, testable=tested, tied=ties, extra_step=excess)


def compare(args, w, tag, suffix, order):
    calls = args.prepared/("calls"+suffix+".tsv")
    labels = args.prepared/("labels"+suffix+".tsv")
    job = w/tag
    run = subprocess.run([args.java,"-XX:ActiveProcessorCount=2","-Xmx2g","-jar",args.jar,"shimao","tree",
                          "--calls",calls,"--labels",labels,"--order",order,"--out",job,"--no-config"],
                         cwd=w, capture_output=True)
    if run.returncode == 3:
        raise FileNotFoundError(run.stderr.decode(errors="replace")[-240:])
    require(run.returncode==0, run.stderr.decode(errors="replace")[-340:])
    require(json.loads((job/"analysis-status.json").read_text())=={"status":"completed","exit_code":0},
            "Unexpected analysis status")
    warnings = (job/"WARNINGS.md").read_text()
    require("Local optimum" in warnings and "mtPhyl" in warnings, "Missing limitations")
    ref = w/(tag+".txt")
    r = subprocess.run([args.rscript,"--vanilla",HERE/"reference.R",job/"tree.nwk",calls,ref],cwd=w)
    if r.returncode == 3:
        raise FileNotFoundError("Install phangorn and ape if allowed")
    r.check_returncode()
    release, ape, sequence, alternatives = ref.read_text().splitlines()
    scores = [int(x) for x in sequence.split()]
    neighbors = [int(x) for x in alternatives.split()]
    search, = rows(job/"search.tsv")
    records = rows(calls)
    accessions = {r["accession"] for r in records}
    fields = list(records[0])[1:]
    require(len(accessions)==len(records)==int(search["tips"]) and
            len(fields)==len(scores)==int(search["markers"]), "Input dimensions changed")
    graph = topology(job/"tree.nwk",accessions)
    informative = missing = recurrent = 0
    called = {r["accession"]:sum(r[k]!="." for k in fields) for r in records}
    for site,p,v in zip(rows(job/"sites.tsv"),fields,scores,strict=True):
        counts = Counter(r[p] for r in records)
        count = counts.pop(".",0)
        low = max(0,len(counts)-1)
        test = sum(n>=2 for n in counts.values())>=2
        require(site["position"]==p and site["informative"]==str(test).lower() and
                [int(site[k]) for k in ("called","minimum","steps","extra")]==
                [len(records)-count,low,v,v-low], "Wrong site score or coverage")
        informative += test
        missing += count
        recurrent += v>low
    require([int(search[k]) for k in ("informative","missing","score","extra_step_sites")]==
            [informative,missing,sum(scores),recurrent], "Search totals differ")
    require(int(search["initial_score"])>=sum(scores) and search["order"]==order and
            search["method"]=="stepwise_nni" and min(neighbors)>=sum(scores), "Check local optimum")
    panels = rows(labels)
    names = list(panels[0])[1:]
    summaries = rows(job/"labels.tsv")
    group_rows = rows(job/"groups.tsv")
    tip_rows = rows(job/"tips.tsv")
    require([x["set"] for x in summaries]==names and all(r["set"] in names for r in group_rows+tip_rows),
            "Panel identity differs")
    require(all(int(r["called"])==called[r["accession"]] for r in tip_rows), "Tip coverage differs")
    checked = {}
    for summary in summaries:
        name = summary["set"]
        panel = {r["accession"]:r[name] for r in panels}
        require(set(panel)==accessions, "Panel accessions differ")
        tips = [r for r in tip_rows if r["set"]==name]
        groups = [r for r in group_rows if r["set"]==name]
        checked[name] = review(graph,panel,tips,groups,summary,name)
    revised = {r["accession"]:r for r in panels if r["earlier"]!="." and r["earlier"]!=r["published"]}
    tally = Counter()
    for row in tip_rows:
        if row["set"]=="published" and row["accession"] in revised:
            key = revised[row["accession"]]
            tally[key["earlier"],key["published"],row["penalty"],len(row["optimal"].split("|"))] += 1
    files = {s:sha(job/s) for s in ["tree.nwk","sites.tsv","tips.tsv","labels.tsv","groups.tsv","search.tsv"]}
    return dict(inputs=[sha(calls),sha(labels)], phangorn=release, ape=ape, search=search, panels=checked,
                nearest_neighbors=len(neighbors), min_neighbor_score=min(neighbors),
                equal_neighbors=neighbors.count(sum(scores)), revised=sorted([*k,v] for k,v in tally.items()),
                independent_score=sum(scores), site_checks=len(scores), files=files)


def main(args):
    require(not os.path.lexists(args.out), "Preserve the existing report. Choose a fresh output path")
    args.prepared = args.prepared.resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    pins = json.loads((HERE/"sources.json").read_text())["derived"]
    require(all(sha(args.prepared/k)==h for k,h in pins.items()), "Prepared inputs differ from P071")
    with tempfile.TemporaryDirectory() as place:
        w = Path(place)
        report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                      reference_sha256=sha(HERE/"reference.R"), inputs=pins)
        for tag,suffix,order in [("primary","","ascending"),("reverse","","descending"),
                                 ("positive","-positive","ascending")]:
            report[tag] = compare(args,w,tag,suffix,order)
    require(all(sha(args.prepared/k)==h for k,h in pins.items()), "Inputs changed")
    report["status"]="PASS"
    with args.out.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java",default="java")
    p.add_argument("--rscript",default="Rscript")
    for key in ("jar","prepared","out"):
        p.add_argument("--"+key,type=Path,required=True)
    os.umask(0o077)
    try:
        main(p.parse_args())
    except (FileNotFoundError,PermissionError) as exc:
        print("SKIP3. Restore the public inputs, permissions or required programs if permitted, otherwise skip.",exc,file=sys.stderr)
        sys.exit(3)
    except (ValueError,TypeError,IndexError,KeyError,StopIteration,OSError,subprocess.CalledProcessError) as exc:
        print("FAIL2. Check input hashes, tree scores and label comparisons before retrying.",exc,file=sys.stderr)
        sys.exit(2)
