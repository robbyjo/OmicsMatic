"""Compare both historical BEAST2 TreeAnnotator releases directly and through the packaged Java command."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from original_clades import ca_root, compare, source_panel


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def invoke(cmd, log):
    with log.open("wb") as stream:
        return subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT,timeout=360).returncode


def controls(refs, work):
    base=refs/"primate-mtDNA.trees"
    long=refs/"primate-mtDNA_long.trees"
    zipped=work/"primate.trees.gz"
    with gzip.open(zipped,"wb") as f:
        f.write(base.read_bytes())
    # An actual sampled topology from the retained region, with its original translation.
    text=base.read_text()
    trees=list(re.finditer(r"(?im)^\s*tree\s+[^=]+?=\s*.+?;\s*$",text))
    target=work/"sampled-target.tree"
    target.write_text(text[:trees[0].start()]+trees[800][0]+"\nEnd;\n")
    short=work/"ten-posterior-draws.trees"
    short.write_text(text[:trees[0].start()]+"\n".join(t[0] for t in trees[:10])+"\nEnd;\n")
    trait=work/"numeric-traits.trees"
    lines=["#NEXUS","Begin trees;","Translate 1 A, 2 B, 3 C;"]
    for i in range(90):
        values=f"&rating={i%3},location={{{math.sin(i*.2)+i*.005},{math.cos(i*.37)+i*.003}}}"
        lines.append(f"tree STATE_{i} = ((1:1,2:1)[{values}]:1,3:2)[{values}]:0;")
    trait.write_text("\n".join(lines+["End;"])+"\n")
    common=["--burnin-percent","10"]
    return {
        "zero_actual_burn":(short,short,["--burnin-percent","1"]),
        "default":(base,base,[]),"mean":(base,base,common+["--heights","mean"]),
        "median_low_memory":(base,base,common+["--heights","median","--low-memory","true"]),
        "keep":(base,base,common+["--heights","keep"]),"ca":(base,base,common+["--heights","ca"]),
        "threshold":(base,base,common+["--posterior-limit","0.999"]),
        "sampled_target":(base,base,common+["--target-tree",str(target),"--heights","mean"]),
        "long_posterior":(long,long,["--burnin-percent","25","--heights","ca"]),
        "gzip":(zipped,base,common+["--heights","median"]),
        "traits_discrete":(trait,trait,["--force-discrete","true","--hpd2d","0.60","--no-sampled-ancestors","true"]),
        "traits_no_2d":(trait,trait,["--no-hpd2d","true"])}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ("refs","work","jar","out"):
        parser.add_argument("--"+n,type=Path,required=True)
    a=parser.parse_args();a.work.mkdir()
    cases=controls(a.refs,a.work)
    flags={"--burnin-percent":"-burnin","--heights":"-heights","--target-tree":"-target","--posterior-limit":"-limit",
           "--force-discrete":"-forceDiscrete","--low-memory":"-lowMem","--hpd2d":"-hpd2D","--no-hpd2d":"-nohpd2D",
           "--no-sampled-ancestors":"-noSA"}
    releases=("2.6.0","2.6.7")
    @lru_cache(maxsize=None)
    def panel(path,burn):return source_panel(path,burn)
    def run(entry):
        version,name=entry
        inp,uncompressed,options=cases[name]
        original=a.refs/version/"beast.jar"
        out=a.work/(version+"-"+name);out.mkdir()
        direct=out/"direct.tree"
        option=dict(zip(options[::2],options[1::2]))
        source=[]
        for k,v in option.items():
            source.append(flags[k])
            if v!="true":source.append(v)
        java=["java","-Djava.awt.headless=true","-Duser.language=en","-cp",str(original),"beast.app.treeannotator.TreeAnnotator"]
        dex=invoke(java+source+[str(uncompressed),str(direct)],out/"direct.log")
        cli=["java","-jar",str(a.jar),"treeannotator","summarize-original","--release",version,"--trees",str(inp),
             "--beast-jar",str(original),*options,"--out",str(out/"packaged")]
        pex=invoke(cli,out/"packaged.log")
        actual=out/"packaged/annotated.tree"
        if dex or pex or not direct.is_file() or not actual.is_file():
            raise ValueError("Original or packaged case failed at "+str(out))
        if direct.read_bytes()!=actual.read_bytes():raise ValueError("Original output differs at "+str(out))
        r={"direct_exit":dex,"packaged_exit":pex,"complete_nexus_byte_identical":True,"bytes":actual.stat().st_size,
           "annotated_tree_sha256":sha(actual),"options":{k:(Path(v).name if k=="--target-tree" else v) for k,v in option.items()}}
        if not name.startswith("traits"):
            samples=panel(uncompressed,int(option.get("--burnin-percent","0")))
            r.update(compare(actual,samples,"--target-tree" not in option,float(option.get("--posterior-limit","0"))))
            mode=option.get("--heights","ca")
            if mode=="ca" or (mode=="keep" and version=="2.6.0"):
                r["ca_root"]=ca_root(actual,samples,version)
        else:
            output=actual.read_text()
            if name=="traits_discrete" and ("length.set" not in output or "location_60%HPD_modality" not in output):
                raise ValueError("Expected original discrete and bivariate HPD metadata")
            if name=="traits_no_2d" and "HPD_modality" in output:
                raise ValueError("Original did not suppress the bivariate interval")
        warn=out/"packaged/WARNINGS.md"
        if version=="2.6.0" and name=="keep" and (not warn.exists() or "common-ancestor" not in warn.read_text()):
            raise ValueError("Material historical behavior missing from user warning")
        notice=warn.read_text() if warn.exists() else ""
        actual_warning="CAheight_mean" in notice
        expected_warning=r.get("ca_root",{}).get("zero_placeholders_in_original_metadata",0)>0
        if expected_warning != actual_warning or (actual_warning and "retained samples" not in notice):
            raise ValueError("Unexpected zero-padding warning at " + str(out))
        r["warned_about_zero_padded_annotations"]=actual_warning
        return version,name,r
    results={v:{} for v in releases}
    with ThreadPoolExecutor(3) as pool:
        for version,name,r in pool.map(run,[(v,n) for v in releases for n in cases]):
            results[version][name]=r
    for v in releases:
        kept=results[v]["keep"];ca=results[v]["ca"]
        if (kept["annotated_tree_sha256"]==ca["annotated_tree_sha256"])!=(v=="2.6.0"):
            raise ValueError("Historical keep-height distinction changed")
    bad=a.work/"invalid.trees";bad.write_text("#NEXUS\nBegin trees;\nEnd;\n")
    diagnostics={}
    for n,inp,jar,extra,expected in (("missing_tree",a.work/"missing",a.refs/"2.6.7/beast.jar",[],3),
        ("wrong_original_release",bad,a.refs/"2.6.0/beast.jar",[],3),("empty_tree_block",bad,a.refs/"2.6.7/beast.jar",[],2),
        ("invalid_burnin",a.refs/"primate-mtDNA.trees",a.refs/"2.6.7/beast.jar",["--burnin-percent","100"],2)):
        out=a.work/("negative-"+n)
        observed=invoke(["java","-jar",str(a.jar),"treeannotator","summarize-original","--trees",str(inp),"--beast-jar",str(jar),*extra,"--out",str(out)],a.work/(n+".log"))
        if observed!=expected or (out/"annotated.tree").exists() or not (out/"WARNINGS.md").is_file():raise ValueError(n)
        diagnostics[n]={"exit":observed,"warning_present":True,"scientific_result_published":False}
    report={"status":"PASS","jar_sha256":sha(a.jar),"cases":results,"diagnostics":diagnostics,
            "original_main":"beast.app.treeannotator.TreeAnnotator","source_sample":"CC BY 4.0 Taming the BEAST precooked primate mitochondrial posteriors, 12 taxa",
            "retained_runtime_versions":list(releases),"active_versions":[{"release":v,"beast_jar_sha256":sha(a.refs/v/"beast.jar")} for v in releases]}
    a.out.write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":
    main()
