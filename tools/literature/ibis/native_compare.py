"""Verify complete packaged segment and HBD rows, keeping qualified original C++ discrepancies explicit."""
from collections import Counter
from pathlib import Path
import argparse,hashlib,json,subprocess

def rows(p,header=False):
    if not p.exists():return Counter()
    with p.open() as f:
        if header:next(f)
        return Counter(tuple(line.rstrip("\n").split("\t")) for line in f if line.strip())

def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--work",required=True,type=Path);parser.add_argument("--jar",required=True,type=Path)
    parser.add_argument("--result-dir",default="packaged",help="New directory name inside the work root")
    a=parser.parse_args();root=a.work;out=root/a.result_dir;out.mkdir()
    receipt=[];large=[];nfields=0
    for c in json.loads((root/"native-cases.json").read_text()):
        name=c["name"];dest=out/name;tool=["java","-Xmx1g","-jar",str(a.jar),"ibis","detect","--out",str(dest),"--bfile",c["bfile"]]
        for k,v in c["options"].items():tool+=["--"+k,str(v).lower()]
        run=subprocess.run(tool,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        assert run.returncode==0,(name,run.stdout)
        tiled=name.startswith(("ceu-","fin-"))
        expected=root/("verified-original" if tiled else "direct")/name
        results={}
        for filename,raw,key in (("segments.tsv","ibis.seg","IBD"),("hbd.tsv","ibis.hbd","HBD")):
            native=rows(dest/filename,True);source=rows(expected/raw)
            assert native==source,(name,key,len(native-source),len(source-native),list(native-source)[:1],list(source-native)[:1])
            count=sum(native.values());stats=dict(rows=count,identical_fields=(12 if key=="IBD" else 11)*count)
            if key=="IBD":stats["types"]={t:sum(v for r,v in native.items() if r[5]==t) for t in ("IBD1","IBD2")};stats["negative_error_flanks"]=sum(v for r,v in native.items() if int(r[10])<0)
            nfields+=stats["identical_fields"];results[key]=stats
            if tiled:
                direct=rows(root/"direct"/name/raw)
                assert native==rows(root/"public-script"/name/filename,True)
                large.append(dict(case=name,table=key,full_original_rows=sum(direct.values()),small_panel_original_and_native_rows=count,full_original_only=sum((direct-native).values()),small_panel_original_and_native_only=sum((native-direct).values())))
        receipt.append(dict(case=name,reference="Exhaustive original calls on <=32 people" if tiled else "Original full panel",checks=results,large_panel_advisory="misread" in (dest/"WARNINGS.txt").read_text()))
        print(name,results,flush=True)
    sha=digest(a.jar)
    data=dict(status="PASS_WITH_REPRODUCED_ORIGINAL_COHORT_SIZE_DISCREPANCY",jar_sha256=sha,case_count=len(receipt),cases=receipt,exact_segment_fields=nfields,
              direct_and_native_basis="All diploid genotypes read from the same SNP-major PLINK bed files. Compared complete multisets of every original column, preserving multiplicities and signed flanking error values.")
    (root/"NATIVE-COMPARISON.json").write_text(json.dumps(data,indent=2)+"\n")
    large_data=dict(status="PASS_WITH_REPRODUCED_ORIGINAL_COHORT_SIZE_DISCREPANCY",jar_sha256=sha,
        source_commit="664c53088181dd4b5b1b246a9ab69456d42b202c",source_component="IBIS.cc interleaveAndConvertData shifts its 64-bit upper-half word by 64 through 127 bits; the result of these shifts is undefined in C++.",
        populations={g:json.loads((root/"tiles"/g/"source-discrepancy.json").read_text()) for g in ("CEU","FIN")},full_panel_outcomes=large,
        scope="Measured with the qualified Linux build. The exact wrong values are toolchain-dependent. Participants can be missed as well as falsely joined. Tile unions preserve all pairwise comparisons and leave the binary unmodified.")
    (root/"NATIVE-ORDER-CONTROL.json").write_text(json.dumps(large_data,indent=2)+"\n")

if __name__=="__main__":main()
