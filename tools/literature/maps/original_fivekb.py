"""Compare the older 5-kb published BEDPE using the May-2023 FEATHER files at its actual resolution."""
import argparse
from hashlib import sha1, sha256
import json
from pathlib import Path
import sys
from original_references import EXAMPLE, fetch
from original_compare import compare, digest, table, run
from original_control import run as direct

FEATURE_PATH="MAPS_data_files/mm10/genomic_features/F_GC_M_MboI_5Kb_el.mm10.txt"
GIT_BLOB="f4d05c96c92bd0029e248b46edab7027398bb108"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["refs","work","jar","out"]:
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--python",required=True)
    p.add_argument("--rscript",default="/usr/bin/Rscript")
    p.add_argument("--mirror",action="store_true")
    args=p.parse_args()
    refs,w,jar=[x.resolve() for x in (args.refs,args.work,args.jar)]
    w.mkdir()
    repo,commit=EXAMPLE
    url=f"https://raw.githubusercontent.com/{repo}/{commit}/{FEATURE_PATH}"
    feat=refs/"mm10-features-5kb.tsv"
    data=feat.read_bytes() if feat.exists() else fetch(url)
    if len(data)!=23112658 or sha1(b"blob 23112658\0"+data).hexdigest()!=GIT_BLOB:raise ValueError("Feature blob differs")
    if not feat.exists():feat.write_bytes(data)
    row=dict(name=feat.name,source=url,bytes=len(data),sha256=sha256(data).hexdigest(),git_blob_sha1=GIT_BLOB)
    if args.mirror:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
        row=mirror_original(feat,feat.name,row,"gs://fhs-data/joehanes/omicsmatic/references/maps/ijuric-21222de7-mm10-5kb/")
    o=w/"direct"
    o.mkdir()
    params=dict(line.split("=",1) for line in (refs/"published/maps_test_set1.maps").read_text().splitlines())
    params.update(BIN_SIZE="5000",OUT_DIR=str(o)+"/",MACS2_PATH=str(refs/"input/peaks.narrowPeak"),GF_PATH=str(feat),
                  LONG_PATH=str(refs/"input/contacts")+"/",SHORT_PATH=str(refs/"input/contacts")+"/")
    conf=o/"maps.conf"
    conf.write_text("".join(k+"="+v+"\n" for k,v in params.items()))
    commands=[[args.python,refs/"source/MAPS.py",conf],
              [args.rscript,refs/"source/MAPS_regression_and_peak_caller.r",str(o)+"/","test_set1.5k","5000","19X","None","pospoisson"],
              [args.rscript,refs/"source/MAPS_peak_formatting.r",str(o)+"/","test_set1.5k","2","5000"]]
    codes=[]
    for i,cmd in enumerate(commands):
        codes.append(direct(cmd,o/f"{i}.log"))
        if codes[-1]:break
    receipt=dict(jar_sha256=digest(jar),source_feature=row,source_tracking="Bin width derived from both ends of all 47 older published interactions. Uses the later released test_set1 mm10 FEATHER files; exact older FEATHER and software environment were not versioned with that table.",original_exits=codes)
    if codes==[0,0,0]:
        prep=run(jar,w,"prepare","prepare",["--dataset","test_set1","--bin-size",5000,"--range",1000000,"--autosomes",19,"--sex-chroms","X","--peaks",refs/"input/peaks.narrowPeak","--features",feat,"--long-dir",refs/"input/contacts","--short-dir",refs/"input/contacts"])
        raw=sorted(f.name for f in o.glob("reg_raw.*") if f.suffix in (".and",".xor"))
        counts=[compare(o/f,prep/f)["rows"] for f in raw]
        fit=run(jar,w,"fit","fit-call-original",["--reg-dir",o,"--dataset","test_set1.5k","--bin-size",5000,"--autosomes",19,"--sex-chroms","X","--rscript",args.rscript])
        native=run(jar,w,"native","call-peaks",["--fits",fit/"fits.tsv","--bin-size",5000])
        n="test_set1.5k.2.sig3Dinteractions.bedpe"
        receipt.update(prepare_files=len(raw),prepare_rows=sum(counts),adapter=compare(o/n,fit/n),native=compare(o/n,native/"sig3Dinteractions.bedpe"))
        e=next((refs/"historical").glob("*.bedpe"))
        h,aa=table(e)
        k,bb=table(o/n)
        assert h==k
        old={tuple(v[:6]):v for v in aa};new={tuple(v[:6]):v for v in bb}
        assert len(old)==len(aa) and len(new)==len(bb)
        common=set(old)&set(new)
        countsame=lambda fld:sum(old[k][h.index(fld)]==new[k][h.index(fld)] for k in common)
        receipt["published"]=dict(earlier_rows=len(old),current_rows=len(new),shared_anchors=len(common),earlier_only=len(old)-len(common),current_only=len(new)-len(common),
                                  shared_with_equal_count=countsame("count"),shared_with_equal_class=countsame("ClusterType"),shared_with_equal_summit=countsame("ClusterSummit"))
    else:
        raise ValueError("Original five-kilobase example failed: "+str(codes))
    receipt["status"]="PASS"
    with args.out.open("x") as f:json.dump(receipt,f,indent=2)


if __name__=="__main__":
    main()
