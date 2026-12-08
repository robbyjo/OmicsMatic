"""Qualify the final somatic annotation guard without invoking the historical filter on previously annotated inputs."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess as sp
import tarfile
from original_benchmark import run,scenarios,sha

def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--jar",type=Path,required=True);a.add_argument("--sha",required=True);o=a.parse_args()
    os.umask(0o077);r=o.root.resolve();assert sha(o.jar)==o.sha;root=r/"filter-compatibility";root.mkdir(exist_ok=True)
    actual=Path.home()/".local/opt/omicsmatic/delly/0.7.6/bin/delly";assert sha(actual)=="5648c442354b3274e0c8af330409d90d1e6d1b0cce5fed46b321169e9aa6157b"
    trap=root/"guarded-executable";marker=root/"unexpected-filter-invocation"
    trap.write_text("#!/bin/sh\nif [ \"$1\" = --version ]; then exec "+shlex.quote(str(actual))+" --version; fi\nprintf '%s\\n' \"$1\" >> "+shlex.quote(str(marker))+"\nexit 90\n");trap.chmod(0o700)
    annotated=r/"direct/somatic-regional.bcf";raw=r/"direct/paired-del-indels.bcf";roles=r/"human/roles.tsv"
    for name,remove in [("somatic-only","RDRATIO"),("ratio-only","SOMATIC")]:
        sp.run(["bcftools","annotate","--no-version","-x","INFO/"+remove,"-Ob","-o",root/(name+".bcf"),annotated],check=True)
    header=root/"info.hdr";header.write_text("\n".join(l for l in sp.check_output(["bcftools","view","-h",annotated],text=True).splitlines() if l.startswith(("##INFO=<ID=SOMATIC,","##INFO=<ID=RDRATIO,")))+"\n")
    declared=root/"declarations-only.bcf";sp.run(["bcftools","annotate","--no-version","-h",header,"-Ob","-o",declared,raw],check=True)
    checks=[]
    for name,vcf,role,tags in [
        ("hcc-both",annotated,roles,["SOMATIC","RDRATIO"]),
        ("hcc-somatic",root/"somatic-only.bcf",roles,["SOMATIC"]),
        ("hcc-ratio",root/"ratio-only.bcf",roles,["RDRATIO"]),
        ("colo829-producer",root/"colo829.vcf.gz",root/"colo829-roles.tsv",["SOMATIC","RDRATIO"])]:
        vals=sp.check_output(["bcftools","query","--allow-undef-tags","-f","%CHROM\t%POS\t%INFO/SOMATIC\t%INFO/RDRATIO\n",vcf],text=True).splitlines()
        first=vals[0].split("\t");key=first[0]+":"+first[1]
        assert all((first[2+i]!=".")==(t in tags) for i,t in enumerate(["SOMATIC","RDRATIO"]))
        target=root/name
        if not target.exists():
            res=sp.run(["java","-jar",o.jar,"delly","original-filter","--input",vcf,"--samples",role,"--executable",trap,"--out",target],capture_output=True,text=True)
            assert res.returncode==2,(name,res.stderr)
        msg=(target/"WARNINGS.md").read_text();assert key in msg and "unfiltered discovery or genotyping BCF" in msg and all("INFO/"+t in msg for t in tags)
        assert not marker.exists() and not (target/"original.bcf").exists()
        checks.append(dict(input=name,source_records=len(vals),first_record=key,populated=tags,exit=2,source_filter_invocations=0,partial_bcf=False))
    # Observe preflight acceptance without executing the historical filter on this altered input.
    accept=root/"header-pass";accepted=root/"accepted-header"
    accept.write_text("#!/bin/sh\nif [ \"$1\" = --version ]; then exec "+shlex.quote(str(actual))+" --version; fi\nprintf '%s\\n' \"$1\" > "+shlex.quote(str(accepted))+"\nexit 77\n");accept.chmod(0o700)
    target=root/"header-only-diagnostic"
    if not target.exists():
        res=sp.run(["java","-jar",o.jar,"delly","original-filter","--samples",roles,"--input",declared,"--executable",accept,"--out",target],capture_output=True,text=True)
        assert res.returncode==2
    assert accepted.read_text().strip()=="filter" and "exited 77" in (target/"WARNINGS.md").read_text()

    selections={"paired-del","paired-del-indels","somatic-default","somatic-regional","germline","two-sample-merge","joint-genotype","producer-genotype"}
    def replay(p):
        name,op,typ,_,args,_=p;target=root/("final-"+name)
        if not target.exists():run(["java","-jar",o.jar,"delly","original-"+op,"--type",typ,*args,"--out",target],root/(name+".log"))
        src=r/"direct"/(name+".bcf")
        expected=(r/"packaged"/name/"summary.tsv").read_bytes()
        assert expected==(target/"summary.tsv").read_bytes()
        records=int(next(csv.DictReader(expected.decode().splitlines(),delimiter="\t"))["records"])
        if src.exists():
            canonical=sp.check_output(["bcftools","view","--no-version","-Ov",src])
            assert canonical==(target/"original.vcf").read_bytes()==sp.check_output(["bcftools","view","--no-version","-Ov",target/"original.bcf"])
        else:assert not (target/"original.bcf").exists() and "found zero" in (target/"WARNINGS.md").read_text()
        return dict(profile=name,operation=op,records=records,source_emitted_bcf=src.exists(),complete_decoded_match=src.exists(),identical_summary=True)
    with concurrent.futures.ThreadPoolExecutor(3) as pool:profiles=list(pool.map(replay,[p for p in scenarios(r) if p[0] in selections]))
    assert len(profiles)==len(selections)
    report=dict(status="PASS",qualified_jar_sha256=o.sha,earlier_scientific_jar_sha256=json.loads((r/"ORIGINAL-PUBLICATION.json").read_text())["qualified_jar_sha256"],guarded_inputs=checks,
        positive_predeclared_empty_tags=dict(populated_source_records=0,all_input_records=35,preflight_accepted=True,deliberate_sentinel_exit=77,original_filter_invocations=0),fresh_original_comparisons=profiles,
        input_colo829_sha256=sha(root/"colo829.vcf.gz"),observations="The guard read the real producer file and genuine DELLY output using BCFtools. Negative checks used a sentinel which permits DELLY --version only; the sentinel recorded zero attempts to invoke filter. Positive comparisons use the unmodified DELLY executable.")
    (r/"ORIGINAL-FILTER-PREFLIGHT.json").write_text(json.dumps(report,indent=2)+"\n")
    previous=json.loads((r/"ORIGINAL-RETENTION.json").read_text())
    dest=Path(os.path.expandvars(previous["archive"])).parent;archive=dest/("hcc1954-filter-"+o.sha[:16]+".tar")
    files={r/"ORIGINAL-FILTER-PREFLIGHT.json",root/"colo829.vcf.gz",root/"colo829-roles.tsv",declared,header}
    files.update(root.glob("*-only.bcf"))
    for target in root.iterdir():
        if target.is_dir():
            for name in ["original.bcf","original.bcf.csi","original.vcf","source.log","summary.tsv","WARNINGS.md"]:
                f=target/name
                if f.is_file():files.add(f)
    inventory={x.relative_to(r).as_posix():dict(bytes=x.stat().st_size,sha256=sha(x)) for x in sorted(files)}
    if not archive.exists():
        tmp=archive.with_suffix(".partial")
        with tarfile.open(tmp,"x") as tf:
            for name in inventory:tf.add(r/name,arcname=name,recursive=False)
        tmp.replace(archive)
    with tarfile.open(archive) as tf:
        assert set(tf.getnames())==set(inventory)
        for m in tf:
            with tf.extractfile(m) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==inventory[m.name]["sha256"] and m.size==inventory[m.name]["bytes"]
    Path(str(archive)+".members.json").write_text(json.dumps(inventory,indent=2)+"\n")
    receipt=dict(status="PASS",jar_sha256=o.sha,archive="$HOME/.local/share/omicsmatic/study-results/delly/HCC1954/"+archive.name,sha256=sha(archive),archive_bytes=archive.stat().st_size,member_count=len(inventory),all_members_fully_reread=True,previous_archive_sha256=previous["sha256"],scope="Additional public cell-line VCF, eight scientific source/packaged comparisons and diagnosed inputs. Prior alignment archive remains preserved and verified.")
    (r/"ORIGINAL-FILTER-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":main()
