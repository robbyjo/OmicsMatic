#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify two-stage grouping against PLINK, the P200 tables and all 632-sample omissions."""
import argparse
import collections
from decimal import Decimal
import io
import json
from pathlib import Path
import re
import runpy
import shutil
import sys
import urllib.error
import xml.etree.ElementTree as ET
import zipfile

HERE = Path(__file__).resolve().parent
ops = runpy.run_path(str(HERE.parent / "plink_strata/verify.py"))
execute, read, table = [ops[k] for k in ("execute", "read", "table")]
ref = runpy.run_path(str(HERE / "reference.py"))
fetch, sha, PAPER, WORKBOOK = [ref[k] for k in ("fetch", "sha", "PAPER", "WORKBOOK")]
PRIMARY, SECONDARY = Decimal("5e-8"), Decimal("5e-7")


def studies(local):
    def payload(url, checksum):
        raw = (local / url.rsplit("/",1)[1]).read_bytes() if local else fetch(url)
        if sha(raw) != checksum:
            raise ValueError("Public paper file differs from verified edition")
        return raw

    paper = payload(PAPER, "a4302e5a85f213028cbe3cd664b4f97a3ceb06651c43def1e1815c4d3ea764d9")
    raw = payload(WORKBOOK, "f2b5c2c595e0797a900c7d15a7b7f4b4f3206a3d74eff6437bde30db21225da1")
    t2 = ET.fromstring(paper).findall(".//table-wrap")[1].findall(".//tbody/tr")
    index = [["".join(c.itertext()).strip() for c in row] for row in t2]
    assert len(index) == 5
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        sheets = [s.attrib["name"] for s in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")]
        strings = ["".join(t.itertext()) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]

        def sheet(i):
            assert sheets[i] == f"Table S{i}"
            result = []
            root = ET.fromstring(book.read(f"xl/worksheets/sheet{i+1}.xml"))
            for row in root.findall(".//{*}row"):
                record = {}
                for cell in row.findall("{*}c"):
                    val = cell.findtext("{*}v")
                    if val is not None:
                        key = re.sub("[0-9]","",cell.get("r"))
                        record[key] = strings[int(val)] if cell.get("t") == "s" else val
                if record:
                    result.append(record)
            return result[2:]

        s1, s2, s3, s22 = [sheet(i) for i in (1,2,3,22)]
    assert list(map(len,(s1,s2,s3,s22))) == [1,3,6,48]
    expected = {}
    meta = [r for r in s22 if r["E"]=="Meta-analysis"]
    assert len(meta) == 8
    assert {(r["A"],r["B"]) for r in meta if r["I"]=="Significant"} == {(r[0],r[1]) for r in index}
    assert {(r["A"],r["B"]) for r in meta if r["I"]=="Suggestive"} == {(r["A"],r["B"]) for r in s2}
    for r in meta:
        tier = "PRIMARY" if r["I"]=="Significant" else "SECONDARY"
        expected[r["B"]] = dict(tier=tier, support="SUPPORTED", p=float(r["H"]), marker=r["A"],
                                alleles=[r["C"],r["D"]])
    for tier, records in [("PRIMARY",s1),("SECONDARY",s3)]:
        for r in records:
            assert float(r["D"]) == 0
            expected[r["B"]] = dict(tier=tier, support="UNSUPPORTED", p=float(r["G"]), marker=r["A"],
                                    alleles=[r["C"]])
    assert len(expected) == 15
    differences = {r["B"]:dict(S2=float(r["F"]), S22=expected[r["B"]]["p"]) for r in s2
                   if abs(float(r["F"])/expected[r["B"]]["p"]-1) > .01}
    assert set(differences) == {"3:89529342"}
    return dict(paper=PAPER, paper_sha256=sha(paper), workbook=WORKBOOK, workbook_sha256=sha(raw),
                supported_P_discrepancies=differences, reported=expected)


def original(work, plink, name, rows, keep):
    if not rows:
        return {}
    table(work/(name+".assoc"), [["SNP","P"], *[(r["id"],r["p"]) for r in rows]])
    execute([plink,"--bfile","panel",*keep,"--clump",name+".assoc","--clump-p1","0.000001",
             "--clump-p2","0.000001","--clump-kb","1000","--clump-r2","0.05","--threads","1",
             "--memory","128","--out",name],work)
    lines = [s.split() for s in (work/(name+".clumped")).read_text().splitlines() if s.strip()]
    owners = {}
    for line in lines[1:]:
        rec = dict(zip(lines[0],line,strict=True))
        index = rec["SNP"]
        members = [] if rec["SP2"] == "NONE" else [s.removesuffix("(1)") for s in rec["SP2"].split(",")]
        for key in [index,*members]:
            assert key not in owners
            owners[key] = index
    assert set(owners) == {r["id"] for r in rows}
    return owners


def expected_assignments(work, plink, name, keep, basis, include):
    rows = read(work/"hits.tsv")
    high = [r for r in rows if Decimal(r["p"]) < PRIMARY]
    lower = [r for r in rows if PRIMARY < Decimal(r["p"]) < SECONDARY]
    assert len(rows) == len(high)+len(lower)
    first = original(work,plink,name+"-1",high,keep)
    sizes = collections.Counter(first.values())
    anchors = [r for r in high if (include=="all" or sizes[first[r["id"]]]>1)
               and (basis=="members" or first[r["id"]]==r["id"])]
    blocked = {r["id"] for r in lower if any(x["chr"]==r["chr"] and
               abs(int(x["pos"])-int(r["pos"])) <= 1000000 for x in anchors)}
    second = original(work,plink,name+"-2",[r for r in lower if r["id"] not in blocked],keep)
    owners = {**first,**second}
    counts = collections.Counter(owners.values())
    status = {key:("PRIMARY" if key in first else "SECONDARY","SUPPORTED" if n>1 else "UNSUPPORTED")
              for key,n in counts.items()}
    return owners, status, blocked


def native_outputs(folder):
    members = read(folder/"membership.tsv")
    held = read(folder/"held.tsv")
    leads = read(folder/"signals.tsv")
    owners = {r["id"]:r["index_id"] for r in members}
    sizes = collections.Counter(owners.values())
    assert len(owners)==len(members) and len(sizes)==len(leads)
    assert all(sizes[r["id"]]==int(r["other_markers"])+1 for r in leads)
    assert all(r["reason"]=="PRIOR_REGION" for r in held)
    assert len({r["id"] for r in held})==len(held)
    return owners, {r["id"]:(r["tier"],r["support"]) for r in leads}, {r["id"] for r in held}


def compare_tables(folder, reported):
    calls = read(folder/"signals.tsv")
    by_pos = {r["chr"]+":"+r["pos"]:r for r in calls}
    assert len(by_pos)==len(calls)
    agreement, different = [], {}
    for pos,item in reported.items():
        r = by_pos.get(pos)
        if not r:
            different[pos] = "absent from calculated indices"
        elif not set(item["alleles"]) <= set(r["id"].split(":")[2:]):
            different[pos] = "different alleles"
        elif (r["tier"],r["support"]) != (item["tier"],item["support"]):
            different[pos] = [r["tier"],r["support"]]
        else:
            agreement.append(pos)
    return dict(matched=len(agreement), missing_or_changed=different, additional=sorted(by_pos.keys()-reported.keys()),
                fixed=sum(r["panel"]=="FIXED" for r in calls),
                calculated=[dict(id=r["id"],p=r["p"],tier=r["tier"],support=r["support"],
                                 others=int(r["other_markers"]),mac=int(r["mac"])) for r in calls])


def sensitivity(work, java, jar, args):
    source = HERE/"LeaveOneOut.java"
    javac = shutil.which("javac",path=str(Path(java).parent))
    if not javac:
        raise FileNotFoundError("Supply a Java development kit for the roster check")
    classes = work/"classes"
    classes.mkdir()
    execute([javac,"--release","17","-encoding","UTF-8","-cp",jar,"-d",classes,source],work)
    import os
    execute([java,"-Xmx768m","-cp",os.pathsep.join((str(classes),str(jar))),
             "org.jlinalg.cli.LeaveOneOut",*args],work)
    baseline = native_outputs(work/"all")
    counts = collections.Counter()
    groups = collections.Counter()
    for i in range(633):
        folder = work/"sensitivity"/f"run-{i}"
        current = native_outputs(folder)
        assert "selected_founders: 632" in (folder/"manifest.yaml").read_text()
        counts["same_assignments"] += current[0] == baseline[0]
        counts["same_decisions"] += current[1] == baseline[1]
        counts["same_holds"] += current[2] == baseline[2]
        for key in set(baseline[1]) | set(current[1]):
            if current[1].get(key) != baseline[1].get(key):
                groups[key] += 1
    return dict(selections=633, samples=632, compared_to_full=dict(counts),
                index_or_support_changes=dict(sorted(groups.items())))


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--plink1", type=Path, required=True)
    parser.add_argument("--data", type=Path)
    parser.add_argument("--paper-dir", type=Path, help="Directory containing the two public PMC files")
    parser.add_argument("--work", type=Path)
    parser.add_argument("--all-omissions", action="store_true")
    args = parser.parse_args()
    java = shutil.which(args.java)
    if not java or not args.plink1.is_file() or not args.jar.is_file():
        print("SKIP3. Supply Java, PLINK 1.9 and the built JAR. Only verification requires PLINK.",file=sys.stderr)
        return 3
    if not args.work or not args.data:
        parser.error("Provide --data and a new --work directory")
    work = args.work.resolve()
    work.mkdir()
    source = args.data
    jar, plink = args.jar.resolve(), args.plink1.resolve()
    raw = (source/"sources.json").read_bytes()
    lock = HERE.parents[2]/"docs/literature/gwas-groups/REFERENCES.json"
    if lock.exists():
        expected = json.loads(lock.read_bytes())
        if sha(raw) != expected["sources_sha256"]:
            raise ValueError("The public reference source record changed. Check release and checksums.")
    data = json.loads(raw)
    if set(data["files"]) != {"eligible.tsv","unmatched.tsv","panel.bim","panel.fam","panel.bed",
                              "founders.keep","hits.tsv"}:
        raise ValueError("Unexpected reference file list")
    for name, digest in data["files"].items():
        raw = (source/name).read_bytes()
        if sha(raw) != digest:
            raise ValueError("Reference checksum mismatch for "+name)
        (work/name).write_bytes(raw)
    study = studies(args.paper_dir)
    raw_rows = read(work/"eligible.tsv")
    assert data["scan"]["rows"] == 13423260 and len(raw_rows) == data["scan"]["eligible"] == 529
    assert data["scan"]["sha256"] == "e8e9f71f4ef732b5047839782873b88c347703786747fcd99a8456e44adc5120"
    assert sum(Decimal(r["p"]) < PRIMARY for r in raw_rows) == 289
    assert data["panel"]["matched"] + len(read(work/"unmatched.tsv")) == len(raw_rows)
    for pos,item in study["reported"].items():
        record, = [r for r in raw_rows if r["chr"]+":"+r["pos"] == pos and
                   set(item["alleles"]) <= {r["effect"],r["other"]}]
        item["deposited_p"] = float(record["p"])
        if item["support"]=="SUPPORTED":
            assert item["p"] == item["deposited_p"]
        else:
            # The supplement prints three significant digits for these seven hits.
            value = Decimal(record["p"])
            half = Decimal(5).scaleb(value.adjusted()-3)
            assert abs(value-Decimal(str(item["p"]))) <= half
    examples, results, exits = [], {}, []
    head = ["plink-clump","leads","--input","hits.tsv","--genome-build","GRCh38","--scope","trait",
            "--bfile","panel","--kb","1000","--r2-list","0.05","--primary-cutoff","5e-8",
            "--cutoff","5e-7","--boundary","strict","--prior-bp","1000000"]
    for label,basis,include,keep in [("all","index","all",[]),("members","members","all",[]),
                                     ("supported","index","supported",[]),
                                     ("parents","index","all",["--keep","founders.keep"])]:
        opts = [*head, "--prior-basis",basis,"--prior-include",include,*keep]
        command = [*opts,"--out",label,"--no-log","--no-config"]
        examples.append("java -jar omicsmatic.jar "+" ".join(command))
        run = execute([java,"-jar",jar,*command],work)
        assert "WARNING" in run.stderr
        owners, status, held = native_outputs(work/label)
        expected = expected_assignments(work,plink,label,keep,basis,include)
        assert (owners,status,held) == expected, (label, sorted(set(owners.items())^set(expected[0].items()))[:8])
        assert len(held)+len(owners)==data["panel"]["matched"]
        calculated = compare_tables(work/label,study["reported"])
        results[label] = dict(assigned=len(owners),indices=len(status),held=len(held),
                              panel_size=data["panel"]["without_parents" if keep else "samples"],
                              owners_sha256=sha(json.dumps(owners,sort_keys=True).encode()),**calculated)
        if label=="all":
            baseline = opts
    for option, value, code in [("--bfile","absent",3),("--input","absent.tsv",3),
                                ("--prior-basis","bad",2),("--primary-cutoff","1e-5",2)]:
        case = "bad"+str(len(exits))
        cmd = list(baseline)
        cmd[cmd.index(option)+1] = value
        r = execute([java,"-jar",jar,*cmd,"--out",case,"--no-log","--no-config"],work,code)
        assert ("FAIL2" if code==2 else "SKIP3") in r.stderr
        assert (work/case/"WARNINGS.md").is_file() and not (work/case/"signals.tsv").exists()
        exits.append(code)
    roster = sensitivity(work,java,jar,baseline[1:]) if args.all_omissions else None
    print(json.dumps(dict(examples=examples,exit_checks=exits,study=study,cases=results,
                          scan=data["scan"],unmatched=read(work/"unmatched.tsv"),roster=roster),indent=2))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (FileNotFoundError,urllib.error.URLError,TimeoutError) as error:
        print(f"SKIP3. Restore the input or source and retry in a fresh directory. {error}",file=sys.stderr)
        sys.exit(3)
