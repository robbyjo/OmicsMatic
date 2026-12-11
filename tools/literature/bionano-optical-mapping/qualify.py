"""Replay copy-number and original VCF comparisons using the generation-pinned reference files."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
from verify_cnv import digest, verify as verify_cnv
from verify_coverage import verify as verify_coverage


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","java","references","python2","direct-vcf","work"):
        parser.add_argument("--"+name,type=Path,required=True)
    args = parser.parse_args()
    refs, work = args.references, args.work
    work.mkdir(parents=True,exist_ok=False)
    java = [str(args.java),"-Xmx2g","-jar",str(args.jar),"bionano"]
    def run(op, argv, name):
        out = work/name
        subprocess.run([*java,op,*map(str,argv),"--out",str(out),"--no-config","--no-log"],check=True)
        return out

    cnv = {}
    om = refs/"OMKar"
    calls, labels = om/"cnv_calls_exp.txt", om/"cnv_rcmap_exp.txt"
    for name, extra in [("inventory",[]),("filters",["--min-confidence","0.99","--max-mask-fraction","0.3","--exclude-masked","true"])]:
        out = run("cnv-review",["--input",calls,"--labels",labels,*extra],"cnv-"+name)
        cnv[name] = verify_cnv(calls,labels,out/"calls.tsv",0.99 if extra else None,0.3 if extra else None,bool(extra))

    solve37_calls = {}
    for sample in ("S21-7D","S21-6D","S21-11D"):
        release = refs/("hiPSC-"+sample)
        segments, measurements = release/"cnv_calls_exp.txt", release/"cnv_rcmap_exp.txt"
        out = run("cnv-review",["--input",segments,"--labels",measurements],"calls-"+sample)
        solve37_calls[sample] = verify_cnv(segments,measurements,out/"calls.tsv",None,None,False)

    query, *controls = [refs/("hiPSC-"+sample)/"cnv_rcmap_exp.txt" for sample in ("S21-7D","S21-6D","S21-11D")]
    control_list = work/"controls.txt"
    control_list.write_text("\n".join(str(x.resolve()) for x in controls)+"\n",encoding="utf8")
    out = run("normalize-coverage",["--input",query,"--controls",control_list],"coverage")
    coverage = verify_coverage(query,controls,out/"labels.tsv")

    prefix = "exp_refineFinal1_merged"
    giab = refs/"GIAB-HG002"
    script = refs/"Bionano-smap2vcf/smap_to_vcf_v2.py"
    out = run("smap-to-vcf",["--input",giab/(prefix+"_filter_inversions_nmc.smap"),
               "--reference",giab/(prefix+"_r.cmap"),"--xmap",giab/(prefix+".xmap"),
               "--accession","GCA_000001405.15","--sample","HG002","--python",args.python2,"--script",script],"vcf")
    output = out/"calls.vcf"
    source = giab/(prefix+"_filter_inversions_nmc.vcf")
    actual, direct, published = [p.read_text("utf8").splitlines() for p in (output,args.direct_vcf,source)]
    def stable(lines): return [x for x in lines if not x.startswith("##fileDate=")]
    assert stable(actual) == stable(direct), "Packaged and direct upstream VCF differ"
    def body(lines): return [x for x in lines if x and not x.startswith("#")]
    a, b = body(actual), body(published)
    common = sum((Counter(a)&Counter(b)).values())
    log = (out/"original.log").read_text("utf8",errors="replace").splitlines()
    warn_count = sum(line.lstrip().upper().startswith("WARNING") for line in log)
    assert warn_count > 0 and str(warn_count) in (out/"WARNINGS.md").read_text("utf8")
    assert json.loads((out/"analysis-status.json").read_bytes())["status"] == "completed-with-warnings"
    conversion = dict(original_converter_sha256=digest(script), packaged_vcf_sha256=digest(output),
                      direct_linux_vcf_sha256=digest(args.direct_vcf), all_direct_lines_except_date_matched=True,
                      direct_records=len(a),source_vcf_sha256=digest(source),deposited_records=len(b),
                      exact_shared_records=common, only_in_packaged=len(a)-common,only_in_deposited=len(b)-common,
                      packaged_reference=next(x for x in actual if x.startswith("##reference=")),
                      deposited_reference=next(x for x in published if x.startswith("##reference=")),
                      upstream_warning_lines=warn_count)
    result = dict(status="PASS",jar_sha256=digest(args.jar),cnv=cnv,solve37_calls=solve37_calls,coverage=coverage,conversion=conversion)
    (work/"comparison.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")


if __name__ == "__main__":
    main()
