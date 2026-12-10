#!/usr/bin/env python3
"""Paired independent original-versus-packaged checks on released human TIP49 and numerical controls."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import zipfile

RELEASE = "SAINTexpress_v3.6.1__2015-05-03"
ARCHIVE_HASH = "5b14c10620194b76712a3d2be53b48ea9c5f526d37f58b6f7f4a1cf1e9f793bd"
PARAMS = ("frequency", "ncounts", "ncontrols")
HEADER = "Bait Prey PreyGene Spec SpecSum AvgSpec NumReplicates ctrlCounts AvgP MaxP TopoAvgP TopoMaxP SaintScore logOddsScore FoldChange BFDR boosted_by".split()

def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def check(condition, message):
    if not condition:
        raise ValueError(message)

def run(command, cwd, expected=0):
    args = [str(item) for item in command]
    process = subprocess.run(args, cwd=cwd, capture_output=True, timeout=300)
    if process.returncode != expected:
        text = (process.stdout + process.stderr).decode(errors="replace")[-1600:]
        raise RuntimeError(f"{cwd.name}: exit {process.returncode}, expected {expected}. {text}")

def write(path, text):
    path.write_bytes(text.encode())
    return path

def qualify(args):
    archive, binary, jar, output = (getattr(args, name).resolve() for name in ("archive","binary","jar","out"))
    check(sha(archive) == ARCHIVE_HASH, "Unexpected original ZIP")
    output.mkdir(parents=True, exist_ok=False)
    sample = output / "tip49"
    sample.mkdir()
    with zipfile.ZipFile(archive) as source:
        for name in ("inter.dat","prey.dat","bait.dat"):
            (sample / name).write_bytes(source.read(f"{RELEASE}/example input files/TIP49/{name}"))
        wrong_name = "Windows64/SAINTexpress-int.exe" if platform.system() == "Windows" else "Linux64/SAINTexpress-int"
        wrong = output / Path(wrong_name).name
        wrong.write_bytes(source.read(f"{RELEASE}/Precompiled_binaries/{wrong_name}"))
        wrong.chmod(0o755)
    preys = [line.split("\t")[0] for line in (sample / "prey.dat").read_text().splitlines()]
    groups = [f"g{i}\t" + " ".join(preys[i:i+10]) for i in range(0, min(len(preys),800),7)]
    topology = write(output / "synthetic-memberships.tsv", "term\tmembers\n" + "\n".join(groups) + "\n")
    fixture = output / "controlled"
    fixture.mkdir()
    write(fixture/"prey.dat","SELF\t50\tBAIT\nP\t40\tGENE\nZ\t30\tZERO\nC_PREY\t20\tCONTROL\n")
    write(fixture/"bait.dat","R1\tBAIT\tT\nC1\tIgG\tC\nR2\tBAIT\tT\nC2\tIgG\tC\nR3\tB2\tT\n")
    write(fixture/"inter.dat","R1\tBAIT\tP\t8\nR2\tBAIT\tP\t14\nC1\tIgG\tP\t1\n"
          "C2\tIgG\tP\t2\nR1\tBAIT\tSELF\t6\nR2\tBAIT\tSELF\t13\nR1\tBAIT\tZ\t0\n"
          "C1\tIgG\tC_PREY\t3\nR3\tB2\tP\t40\nR3\tB2\tP\t12\n")
    def packaged(src, outdir, engine, extra):
        return [args.java,"-jar",jar,"saintexpress","score-original","--interactions",src/"inter.dat",
                "--prey",src/"prey.dat","--bait",src/"bait.dat","--binary",engine,"--out",outdir,*extra]
    cases = {}
    default_rows = []
    topology_rows = []
    configs = [
        ("default",sample,{},None), ("target-top1",sample,{"ncounts":1},None),
        ("control-top2",sample,{"ncontrols":2},None), ("frequency-0.15",sample,{"frequency":0.15},None),
        ("combined",sample,{"frequency":0.2,"ncounts":2,"ncontrols":3},None),
        ("known-terms",sample,{},topology), ("known-terms-f015",sample,{"frequency":0.15},topology),
        ("controlled",fixture,{},None),
    ]
    for key, src, options, network in configs:
        direct = output / (key+"-direct")
        direct.mkdir()
        packed = output / (key+"-adapter")
        common = [value for opt in PARAMS if opt in options for value in ("--"+opt,str(options[opt]))]
        original = [binary,*common,src/"inter.dat",src/"prey.dat",src/"bait.dat"]
        extra = list(common)
        if network:
            original.append(network)
            extra.extend(["--known-interactions",network])
        run(original,direct)
        run(packaged(src,packed,binary,extra),output)
        a, b = direct/"list.txt", packed/"list.txt"
        check(a.read_bytes() == b.read_bytes(),f"Direct and normal output bytes differ in {key}")
        with a.open(newline="") as file:
            reader = csv.DictReader(file, delimiter="\t")
            check(reader.fieldnames == HEADER,"Changed original schema")
            rows = list(reader)
        check(len(rows)==(4 if key=="controlled" else 5521),f"Incorrect source row count for {key}")
        score = dict(rows=len(rows),columns=len(HEADER),bytes=a.stat().st_size,sha256=sha(a),
                     byte_identical=True,bfdr_at_most_0_05=sum(float(i["BFDR"])<=0.05 for i in rows),
                     nonempty_boosted_by=sum(bool(i["boosted_by"]) for i in rows),
                     topo_avgp_changed=sum(i["TopoAvgP"]!=i["AvgP"] for i in rows))
        if key == "default":
            default_rows = rows
            check(score["bfdr_at_most_0_05"]==1666,"Changed default BFDR count")
        elif key == "controlled":
            ids = {(i["Bait"],i["Prey"]): i for i in rows}
            check(ids["BAIT","SELF"]["SpecSum"]=="0" and ids["BAIT","Z"]["SpecSum"]=="0"
                  and ids["B2","P"]["SpecSum"]=="12" and all(k[1]!="C_PREY" for k in ids),
                  "Self, explicit zero, repeated count or control-only semantics changed")
            check("Repeated" in (packed/"WARNINGS.md").read_text(),"Lost duplicate-count diagnostic")
        else:
            score["differing_rows_from_default"]=sum(x!=y for x,y in zip(default_rows,rows,strict=True))
            if key == "frequency-0.15":
                check(score["differing_rows_from_default"]==0,"Unexpected frequency effect without topology")
            else:
                check(score["differing_rows_from_default"]>0,f"{key} ineffective")
        if key == "known-terms-f015":
            score["differing_rows_from_default_frequency_with_same_topology"]=sum(x!=y for x,y in zip(topology_rows,rows,strict=True))
            check(score["differing_rows_from_default_frequency_with_same_topology"]==0,"Unexpected frequency effect in 3.6.1 topology scoring")
        if key == "known-terms":
            topology_rows = rows
            check(score["topo_avgp_changed"]>0 and score["nonempty_boosted_by"]>0,"Topology had no effect")
        if options.get("frequency",0.5)!=0.5:
            check("frequency mask" in (packed/"WARNINGS.md").read_text(),"Missing source frequency diagnostic")
        cases[key]=score
    outcomes = {}
    malformed=write(output/"bad-terms.tsv","term\tmembers\nno-tab\n")
    for name,engine,extra,rc in [
        ("unavailable-engine",output/"absent",[],3), ("intensity-engine",wrong,[],3),
        ("zero-frequency",binary,["--frequency","0"],2), ("unit-frequency",binary,["--frequency","1"],2),
        ("zero-targets",binary,["--ncounts","0"],2), ("negative-controls",binary,["--ncontrols","-1"],2),
        ("malformed-topology",binary,["--known-interactions",malformed],2),
    ]:
        target=output/("negative-"+name)
        run(packaged(fixture,target,engine,extra),output,rc)
        check(not (target/"list.txt").exists() and (target/"WARNINGS.md").is_file(),name+" emitted unsupported results")
        outcomes[name]=dict(exit=rc,warning=True,scores_absent=True)
    bad=output/"raw-zero-frequency"
    bad.mkdir()
    run([binary,"--frequency","0",fixture/"inter.dat",fixture/"prey.dat",fixture/"bait.dat"],bad)
    check(not (bad/"list.txt").exists(),"Changed upstream zero-exit invalid-frequency behavior")
    report=dict(status="PASS",platform=platform.platform(),engine="SAINTexpress-spc",version="3.6.1",
                archive_sha256=sha(archive),binary_sha256=sha(binary),jar_sha256=sha(jar),
                fixture="Author-supplied AP-MS TIP49 with 35 test and nine virtual negative-control runs",
                example_input_sha256={p.name:sha(p) for p in sorted(sample.iterdir())},
                cases=cases,negative_controls=outcomes,
                direct_invalid_frequency=dict(exit=0,scores_absent=True))
    (output/"qualification.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:len(report[k]) for k in ["cases","negative_controls"]}))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive","binary","jar","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--java",default="java")
    qualify(parser.parse_args())
