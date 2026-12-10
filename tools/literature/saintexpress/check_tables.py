"""Check matrix conversion and BFDR selection on the original TIP49 example."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess


def rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def write(path, header, data):
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writerow(header)
        writer.writerows(data)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","example","binary","out","receipt"):
        ap.add_argument("--"+key,type=Path,required=True)
    ap.add_argument("--jar-sha256",required=True)
    a = ap.parse_args()
    jar, example, binary, work = [x.resolve() for x in (a.jar,a.example,a.binary,a.out)]
    assert sha(jar)==a.jar_sha256
    work.mkdir()
    bait, prey, inter = [example / n for n in ("bait.dat","prey.dat","inter.dat")]
    originals = {p.name:sha(p) for p in (bait,prey,inter)}
    design, proteins, observations = map(rows,(bait,prey,inter))
    assert (len(design),len(proteins),len(observations)) == (44,1207,7855)
    assert all(len(r)==2 and r[1].isdigit() for r in proteins)
    labels = {ip:b for ip,b,_ in design}
    counts = {(p,ip):v for ip,b,p,v in observations if labels[ip]==b}
    assert len(counts)==len(observations)
    ips = [r[0] for r in reversed(design)]
    write(work/"design.tsv",["run","bait","role"],design)
    write(work/"preys.tsv",["prey","length"],proteins)
    write(work/"counts.tsv",["prey",*ips],([p,*[counts.get((p,i),".") for i in ips]] for p,_ in proteins))

    def run(name, op, *flags):
        out = work/name
        subprocess.run(["java","-jar",str(jar),"saintexpress",op,*map(str,flags),"--out",str(out)],check=True)
        return out

    cv = run("converted","prepare","--design",work/"design.tsv","--counts",work/"counts.tsv","--preys",work/"preys.tsv")
    assert rows(cv/"bait.txt")==design and rows(cv/"prey.txt")==proteins
    assert Counter(map(tuple,rows(cv/"interactions.txt")))==Counter(map(tuple,observations))
    direct = work/"direct"
    direct.mkdir()
    subprocess.run([str(binary),str(inter),str(prey),str(bait)],cwd=direct,check=True,stdout=subprocess.DEVNULL)
    original = run("original","score-original","--binary",binary,"--interactions",cv/"interactions.txt",
                   "--prey",cv/"prey.txt","--bait",cv/"bait.txt")
    expected, found = rows(direct/"list.txt"),rows(original/"list.txt")
    assert expected[0]==found[0] and sorted(expected[1:])==sorted(found[1:]) and len(found)==5522
    bfdr = found[0].index("BFDR")
    selections = {}
    for name,num in (("zero","0"),("study","0.05"),("all","1")):
        cutoff = Decimal(num)
        out = run(name,"select","--list",original/"list.txt","--max-bfdr",num)
        want = [r for r in found[1:] if Decimal(r[bfdr])<=cutoff]
        assert rows(out/"selected.tsv")==[found[0],*want]
        groups = {r[0]:tuple(map(int,r[1:])) for r in rows(out/"summary.tsv")[1:]}
        for b in {r[0] for r in found[1:]}:
            tests = [Decimal(r[bfdr]) for r in found[1:] if r[0]==b]
            assert groups[b]==(len(tests),sum(v<=cutoff for v in tests),sum(v==cutoff for v in tests))
        selections[num] = dict(selected=len(want),exactly_at_cutoff=sum(Decimal(r[bfdr])==cutoff for r in want))
    assert all(sha(example/n)==h for n,h in originals.items())
    result = dict(status="PASS",jar_sha256=sha(jar),original_binary_sha256=sha(binary),original_input_sha256=originals,
                  input_design_runs=44,input_preys=1207,input_interactions=7855,matrix_columns_reversed=True,
                  converted_interaction_multiset_identical=True,matched_complete_result_rows=len(found)-1,
                  matched_columns=len(found[0]),selections=selections)
    with a.receipt.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
