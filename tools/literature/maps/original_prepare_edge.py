"""Test the original four-bin first peak overlapping an earlier genomic bin, and reversed endpoints."""
import argparse
import json
from pathlib import Path
from original_compare import compare, digest, run, table
from original_control import run as direct


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for field in ["refs","work","jar","out"]:p.add_argument("--"+field, type=Path,required=True)
    p.add_argument("--python",required=True)
    a=p.parse_args()
    root=a.work.resolve()
    root.mkdir()
    inp=root/"input";inp.mkdir()
    params=dict(line.split("=",1) for line in (a.refs/"published/maps_test_set1.maps").read_text().splitlines())
    dest=root/"direct";dest.mkdir()
    features=inp/"features.tsv";peaks=inp/"anchors.bed"
    features.write_text("".join(f"chr1\t{i*10000}\t{(i+1)*10000}\t9000\t0.4\t0.9\n" for i in range(10)))
    peaks.write_text("chr1\t20000\t60000\nchr1\t10000\t20000\nchr1\t80000\t90000\n")
    long=inp/"test_set1.chr1.long.intra.bedpe"
    # Reversal, same-bin and out-of-anchor both-negative observations.
    pairs=[(1,8),(8,1),(2,8),(2,8),(1,7),(2,7),(2,2)]
    long.write_text("".join(f"chr1\t{x*10000}\t{x*10000+10}\tchr1\t{y*10000}\t{y*10000+10}\n" for x,y in pairs))
    (inp/"test_set1.chr1.shrt.vip.bed").write_text("chr1\t20000\t20010\ts1\nchr1\t80000\t80010\ts2\n")
    params.update(OUT_DIR=str(dest)+"/",MACS2_PATH=str(peaks),GF_PATH=str(features),LONG_PATH=str(inp)+"/",SHORT_PATH=str(inp)+"/",N_CHROMS="1",SEX_CHROMS="no")
    config=dest/"maps.conf";config.write_text("".join(k+"="+v+"\n" for k,v in params.items()))
    if direct([a.python,a.refs.resolve()/"source/MAPS.py",config],dest/"original.log"):raise ValueError("Original prepare failed")
    opts=["--dataset","test_set1","--bin-size",10000,"--range",1000000,"--autosomes",1,"--sex-chroms","none","--peaks",peaks,"--features",features,"--long-dir",inp,"--short-dir",inp]
    res={}
    for case,op in [("native","prepare"),("adapter","prepare-original")]:
        o=run(a.jar.resolve(),root,case,op,opts+(["--python",a.python] if case=="adapter" else []))
        checks={g:compare(dest/("reg_raw.chr1.test_set1.10k."+g),o/("reg_raw.chr1.test_set1.10k."+g)) for g in ["and","xor"]}
        if digest(dest/"test_set1.maps.qc")!=digest(o/"test_set1.maps.qc"):raise ValueError("Different QC totals")
        res[case]=checks
    def projected(s):
        h,rr=table(dest/("reg_raw.chr1.test_set1.10k."+s))
        return sorted([int(float(v[h.index(c)])) for c in ["bin1_mid","bin2_mid","count"]] for v in rr)
    an,xo=projected("and"),projected("xor")
    assert an==[[20000,80000,2]] and xo==[[10000,80000,2],[20000,70000,1]],(an,xo)
    with a.out.open("x") as f:
        json.dump(dict(status="PASS",jar_sha256=digest(a.jar),raw_pairs=len(pairs),direct_counted_bins=dict(and_records=an,xor_records=xo),
                       comparisons=res,behavior="Original special-case removes the preceding first-peak bin from the union, including when a second peak independently covers it."),f,indent=2)


if __name__=="__main__":
    main()
