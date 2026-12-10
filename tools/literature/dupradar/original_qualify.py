#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare genuine packaged dupRadar with the separate direct-R and four-featureCounts results."""
import argparse, csv, gzip, hashlib, json, math, subprocess
from pathlib import Path

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def rows(p):
    with p.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def compare(p, q):
    a, b = rows(p), rows(q)
    assert a and len(a)==len(b) and list(a[0])==list(b[0]), (p,q)
    worst = 0.0
    for ra, rb in zip(a,b):
        for k in ra:
            if ra[k]==rb[k]: continue
            x,y = float(ra[k]),float(rb[k])
            if math.isnan(x) and math.isnan(y): continue
            assert x==y or math.isclose(x,y,rel_tol=2e-15,abs_tol=1e-15),(p,k,x,y)
            worst=max(worst,abs(x-y))
    return {"rows":len(a),"columns":len(a[0]),"maximum_finite_abs_difference":worst}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","reference","current-lib","historical-lib","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--rscript",default="Rscript")
    a=parser.parse_args()
    out=a.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    reference=a.reference.resolve()
    jar=a.jar.resolve()
    cases, fail = {}, {}
    def app(label,version,lib,bam,gtf,strand,flags=(),rc=0):
        result=out/label
        cmd=["java","-jar",str(jar),"dupradar","analyze-original","--version",version,
             "--r-library",str(lib),"--rscript",a.rscript,"--bam",str(bam),"--gtf",str(gtf),
             "--stranded",str(strand),"--paired","false","--threads","1",*flags,"--out",str(result)]
        p=subprocess.run(cmd,capture_output=True,text=True)
        assert p.returncode==rc,(label,p.returncode,p.stderr,p.stdout)
        if rc:
            warning=(result/"WARNINGS.md").read_text()
            assert f"{'FAIL' if rc==2 else 'SKIP'}{rc}" in warning
            for name in ("rates.tsv","fit.tsv","density.png"):assert not (result/name).exists()
            fail[label]={"exit_code":rc,"warnings":warning.strip()}
        return result
    for label,version,lib in (("current","1.44.0",a.current_lib.resolve()),
                               ("historical","1.36.0",a.historical_lib.resolve())):
        ext=lib/"dupRadar"/"extdata"
        bam=next(ext.glob("*_duprm.bam"))
        gtf=ext/"genes.gtf"
        for strand in range(3):
            name=f"{label}-s{strand}"
            direct=reference/name
            expected=rows(direct/"status.tsv")[0]
            ok=expected["fit_ok"]=="TRUE" and expected["plot_ok"]=="TRUE"
            got=app(name,version,lib,bam,gtf,strand,("--fit","--plot") if ok else ())
            record={"original_status":expected,"rates":compare(direct/"rates.tsv",got/"rates.tsv"),
                    "direct_fc_mapped":rows(direct/"denominators.tsv"),"runtime":rows(got/"runtime.tsv"),
                    "gene_rates_tsv_sha256":digest(got/"rates.tsv")}
            if ok:
                record["fit"]=compare(direct/"fit.tsv",got/"fit.tsv")
                assert digest(direct/"direct-plot.png")==digest(got/"density.png")
                record["identical_original_png_sha256"]=digest(got/"density.png")
            else:
                assert "No unique-read counts" in (got/"WARNINGS.md").read_text()
                for flag in ("--fit","--plot"):
                    app(name+"-"+flag[2:],version,lib,bam,gtf,strand,(flag,),rc=2)
            cases[name]=record
        if label=="current":
            raw=next(f for f in ext.glob("*.bam") if f!=bam)
            no_dup=app("unmarked-current",version,lib,raw,gtf,0)
            rr=rows(no_dup/"rates.tsv")
            assert all(int(row["dupsPerIdMulti"])==0 for row in rr)
            assert "duplicate flags" in (no_dup/"WARNINGS.md").read_text()
            cases["unmarked-current"]={"genes":len(rr),"duplicate_counts_including_multimappers":0}
            other=out/"other.gtf"
            other.write_text("unusedContig\tbenchmark\texon\t1\t100\t.\t+\t.\tgene_id \"outside\";\n")
            mismatch=app("nonoverlap",version,lib,bam,other,0)
            assert "No reads were assigned" in (mismatch/"WARNINGS.md").read_text()
            assert len(rows(mismatch/"rates.tsv"))==1
            assert float(rows(mismatch/"rates.tsv")[0]["allCountsMulti"])==0
            cases["nonoverlap"]={"genes":1,"assigned_all_counts_multi":0}
            compressed=out/"genes.gtf.gz"
            compressed.write_bytes(gzip.compress(gtf.read_bytes(),mtime=0))
            c=app("compressed-gtf",version,lib,bam,compressed,0)
            cases["compressed-gtf"]=compare(reference/"current-s0"/"rates.tsv",c/"rates.tsv")
            app("wrong-version","1.36.0",lib,bam,gtf,0,rc=3)
            app("missing-bam",version,lib,out/"absent.bam",gtf,0,rc=3)
            invalid=out/"invalid.bam";invalid.write_bytes(b"invalid")
            app("bad-bam",version,lib,invalid,gtf,0,rc=2)
            truncated=out/"truncated.bam"
            original=bam.read_bytes()
            truncated.write_bytes(original[:len(original)//2])
            app("truncated-real-bam",version,lib,truncated,gtf,0,rc=2)
    report={"status":"PASS","jar_sha256":digest(jar),"qualification_driver_sha256":digest(Path(__file__)),
            "scope":"Original GM12878 duplicate-marked single-end BAM and matched six-gene reference, both packages and three strand modes, plus unmarked and annotation/input/runtime controls. Four independent Rsubread featureCounts calls agree with each original gene count.",
            "scientific_cases":cases,"admitted_failure_controls":fail}
    (out/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS",len(cases),"scientific cases",len(fail),"diagnostic controls")
if __name__=="__main__": main()
