"""Replay the published Galaxy chr19 regression panel using both 0.2-8 distributions."""
import argparse
import collections
import concurrent.futures
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import urllib.request
import xml.etree.ElementTree as ET
from original_direct import sha
from original_setup import SHA_ORIGINAL_ELF
from original_compare import run_jar

REVS={"old":"a712270ae9e703969bde0dc3268b047b6aab396f","new":"f55ec1c0dce724ae54e23678d7f7929ff42fa87c"}
ROOT="https://raw.githubusercontent.com/bgruening/galaxytools/"
def download(pair):
    dest,url=pair;dest.parent.mkdir(parents=True,exist_ok=True)
    if not dest.exists():
        with urllib.request.urlopen(url,timeout=45) as src,dest.open("xb") as out:shutil.copyfileobj(src,out)
    return dest
def bundle(root, files):
    target=root/"galaxy-fixtures.tar.gz"
    if not target.exists():
        with target.open("xb") as f,gzip.GzipFile(fileobj=f,mode="wb",mtime=0,filename="") as z,tarfile.open(fileobj=z,mode="w") as t:
            for p in sorted(files):
                raw=p.read_bytes();info=tarfile.TarInfo(p.relative_to(root).as_posix())
                info.size=len(raw);info.mode=0o644;t.addfile(info,io.BytesIO(raw))
    with tarfile.open(target) as t:
        for m in t:assert (root/m.name).read_bytes()==t.extractfile(m).read()
    return target
def compare(source, released):
    a=source.read_text().splitlines();b=released.read_text().splitlines()
    def coords(x):return tuple(x.split("\t")[:3])
    ac={coords(k) for k in a};bc={coords(k) for k in b}
    return {"calculated_rows":len(a),"released_rows":len(b),"overlapping_exact_coordinates":len(ac&bc),
            "all_ten_printed_fields_match_rows":sum((collections.Counter(a)&collections.Counter(b)).values()),
            "all_rows_match":collections.Counter(a)==collections.Counter(b)}
def main():
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("prefix",type=Path)
    p.add_argument("--jar",type=Path);p.add_argument("--jar-sha");o=p.parse_args()
    g=o.root.resolve()/"galaxy";g.mkdir(exist_ok=True);jobs=[]
    files=["example_S"+str(i)+".bedgraph" for i in range(1,9)]
    for kind,ref in REVS.items():
        locations=["tools/metilene/metilene.xml"]+["tools/metilene/test-data/"+f for f in files+["metilene.out"]]
        if kind=="new":locations+=["LICENSE","tools/metilene/macros.xml","tools/metilene/test-data/metilene_bh.out"]
        jobs.extend((g/kind/Path(n).name,ROOT+ref+"/"+n) for n in locations)
    with concurrent.futures.ThreadPoolExecutor(6) as pool:downloaded=list(pool.map(download,jobs))
    for name in files:assert (g/"old"/name).read_bytes()==(g/"new"/name).read_bytes()
    fixture=bundle(g,[p for p in downloaded if p.parent.name=="new"])
    prefix=o.prefix.resolve();exe=prefix/"bin/metilene";other=prefix/"bin/metilene-bioconda"
    assert sha(exe)==SHA_ORIGINAL_ELF
    build=g/"prepared";build.mkdir(exist_ok=True);matrix=build/"metilene_g1_g2.input"
    if not matrix.exists():
        args=["perl",str(prefix/"share/original/metilene_input.pl"),"--in1",",".join(str(g/"old"/f) for f in files[:4]),
              "--in2",",".join(str(g/"old"/f) for f in files[4:]),"-b","/usr/bin/bedtools"]
        with (build/"prepare.log").open("w") as log:subprocess.run(args,cwd=build,stdout=log,stderr=log,check=True)
    assert matrix.exists()
    root=ET.parse(g/"new/metilene.xml").getroot()
    opts={(x.get("name") or x.get("argument","").lstrip("-")):x.get("value") for x in root.findall(".//inputs//param") if x.get("value") is not None and x.get("type") in ("integer","float")}
    params=[("-M","--max-distance","maxdist"),("-m","--min-cpgs","mincpgs"),("-d","--min-diff","minMethDiff"),("-v","--valley","valley")]
    rows={}
    if o.jar:assert sha(o.jar)==o.jar_sha
    for c in ["bonferroni","bh"]:
        name="metilene.out" if c=="bonferroni" else "metilene_bh.out"
        options=[v for flag,_,key in params for v in (flag,opts[key])]
        if c=="bh":options+=["-c","2","-G","1000000"]
        for binary,label in [(exe,"authors"),(other,"bioconda")]:
            raw=build/(label+"-"+c+".tsv")
            with raw.open("w") as out,(build/(label+"-"+c+".log")).open("w") as log:
                subprocess.run([str(binary),"-t","1",*options,str(matrix)],stdout=out,stderr=log,check=True)
            values={"current_0.2.9_fixture":compare(raw,g/"new"/name),"actual_sha256":sha(raw)}
            if c=="bonferroni":values["historical_0.2.6_fixture"]=compare(raw,g/"old"/name)
            if o.jar:
                args=["--matrix",matrix,"--group-a","g1","--group-b","g2","--adjust",c,"--executable",binary]
                args += [v for _,flag,key in params for v in (flag,opts[key])]
                if c=="bh":args+=["--max-segment","1000000"]
                dest=build/("packaged-"+label+"-"+c+"-"+o.jar_sha[:12])
                if dest.exists():raise ValueError("Use a fresh packaged result destination")
                message=run_jar(o.jar,"original-discover",args,dest)
                values["direct_vs_packaged"]=compare(raw,dest/"original.tsv")
                assert values["direct_vs_packaged"]["all_rows_match"]
                if label=="bioconda":
                    assert "varies across binary builds" in message+(dest/"WARNINGS.md").read_text()
                    values["build_difference_warning_verified"]=True
            rows[label+"-"+c]=values
    report={"status":"PASS","comparison_purpose":"Cross-version public regression fixtures; each reported row count is the measured agreement, including divergence.",
            "wrapper_versions":{"old":"0.2.6.1 expected metilene 0.2.6","new":"0.2.9 expected metilene 0.2.9"},
            "repository":"https://github.com/bgruening/galaxytools","wrapper_commits":REVS,"wrapper_numerical_parameters":opts,
            "reference_bundle_sha256":sha(fixture),"reference_bytes":fixture.stat().st_size,
            "samples":8,"matrix_loci":len(matrix.read_text().splitlines())-1,"target_release":"0.2-8","jar_sha256":o.jar_sha,"observed":rows}
    (o.root/"ORIGINAL-GALAXY.json").write_text(json.dumps(report,sort_keys=True,indent=2)+"\n")
    print(report["matrix_loci"],rows)
if __name__=="__main__":main()
