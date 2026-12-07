#!/usr/bin/env python3
"""Exercise the packaged event generator's missing, malformed and already-published output paths."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

def h(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar",type=Path,required=True)
    ap.add_argument("--directory",type=Path,required=True)
    args=ap.parse_args(); root=args.directory.resolve();root.mkdir(parents=True,exist_ok=True)
    good = root/"single.gtf"
    row='19\tsource\texon\t100\t200\t.\t+\t.\tgene_id "gene"; transcript_id "transcript";\n'
    good.write_text(row)
    bad=root/"bad.gtf"; bad.write_text(row.replace("\t100\t200\t","\t210\t200\t"))
    noid=root/"no-id.gtf"; noid.write_text(row.replace("transcript_id","gene_name"))
    missing=root/"missing.gtf"
    existing=root/"existing"; existing.mkdir()
    sentinel=existing/"existing.txt";sentinel.write_text("Prior published results\n");prior=h(sentinel)
    records=[]
    for name,gtf,fmt,extra,code in (
        ("valid-single-isoform",good,"ioi",[],0),
        ("empty-event-family",good,"ioe",["--events","SE"],0),
        ("missing-annotation",missing,"ioe",[],3),
        ("reversed-coordinates",bad,"ioe",[],2),
        ("no-valid-ids",noid,"ioe",[],2),
        ("unsupported-event",good,"ioe",["--events","XX"],2),
        ("unsupported-boundary",good,"ioe",["--boundary","loose"],2),
        ("negative-threshold",good,"ioe",["--threshold","-1"],2),
        ("existing",good,"ioi",[],2)):
        path=root/name
        cmd=["java","-jar",str(args.jar.resolve()),"suppa2","generate-events","--gtf",str(gtf),"--format",fmt,"--out",str(path),*extra]
        r=subprocess.run(cmd,capture_output=True,text=True)
        assert r.returncode==code,(name,r.returncode,r.stderr)
        warnings=(path/"WARNINGS.txt").read_text() if (path/"WARNINGS.txt").is_file() else r.stderr
        if code: assert ("SKIP3" if code==3 else "FAIL2") in warnings and not any(path.glob("events*"))
        if name=="empty-event-family": assert "No transcript pairs" in warnings
        if name=="valid-single-isoform":assert len((path/"events.ioi").read_text().splitlines())==2
        records.append(dict(case=name,exit_code=code,warnings=warnings.strip().replace(str(root),"<test>").replace(str(args.jar.resolve()),"<jar>")))
    assert h(sentinel)==prior and list(existing.iterdir())==[sentinel]
    receipt=dict(status="PASS",jar_sha256=h(args.jar),cases=records,existing_output_unchanged=True)
    (root.parent/"EVENTS-DIAGNOSTICS.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
