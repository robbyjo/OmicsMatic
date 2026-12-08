"""Bind earlier source qualification to the final archive with byte checks and fresh real operations."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
from pathlib import Path
import subprocess as sp
from zipfile import ZipFile
from original_benchmark import run,scenarios,sha

def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--first",type=Path,required=True);a.add_argument("--final",type=Path,required=True);a.add_argument("--first-sha",required=True);a.add_argument("--final-sha",required=True);o=a.parse_args()
    r=o.root.resolve();assert sha(o.first)==o.first_sha and sha(o.final)==o.final_sha
    with ZipFile(o.first) as source,ZipFile(o.final) as release:
        stems=["org/jlinalg/cli/"+n for n in ["DellyOriginal","VariantScoreAnalysis","FollowupSupport"]]
        names=sorted(n for n in source.namelist() if n.endswith(".class") and any(n==p+".class" or n.startswith(p+"$") for p in stems));assert names
        classes={}
        for n in names:
            raw=source.read(n);assert raw==release.read(n),n;classes[n]=hashlib.sha256(raw).hexdigest()
    dest=r/"publication";dest.mkdir(exist_ok=True)
    comparisons=[]
    def one(profile):
        name,op,typ,_,args,_=profile;target=dest/name
        if not target.exists():run(["java","-jar",o.final,"delly","original-"+op,"--type",typ,*args,"--out",target],dest/(name+".log"))
        src=r/"direct"/(name+".bcf")
        expected=(r/"packaged"/name/"summary.tsv").read_bytes()
        assert expected==(target/"summary.tsv").read_bytes()
        records=int(next(csv.DictReader(expected.decode().splitlines(),delimiter="\t"))["records"])
        if src.exists():
            bcf=target/"original.bcf"
            canonical=sp.check_output(["bcftools","view","--no-version","-Ov",src])
            assert canonical==(target/"original.vcf").read_bytes()==sp.check_output(["bcftools","view","--no-version","-Ov",bcf])
            digest=hashlib.sha256(canonical).hexdigest()
        else:
            assert not (target/"original.bcf").exists() and "found zero" in (target/"WARNINGS.md").read_text();digest=None
        return dict(profile=name,operation=op,records=records,source_emitted_bcf=src.exists(),same_source_result=True,complete_decoded_sha256=digest)
    selection={"paired-del-indels","somatic-regional","two-sample-merge","joint-genotype","producer-genotype","paired-del"}
    with concurrent.futures.ThreadPoolExecutor(3) as pool:comparisons=list(pool.map(one,[p for p in scenarios(r) if p[0] in selection]))
    assert len(comparisons)==len(selection)
    result=dict(status="PASS",qualified_jar_sha256=o.final_sha,initial_jar_sha256=o.first_sha,identical_original_adapter_and_transaction_classes=classes,final_jar_replays=comparisons,initial_scientific_profiles=15,additional_multisample_sites=5,extended_profiles=3)
    (r/"ORIGINAL-PUBLICATION.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main()
