"""Run direct scipy.stats calls and compare against a separate packaged process in one pinned environment."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import warnings


def dataset():
    return {
        "U": {"A":[2,4,4,7,9,13,16,23], "B":[0,2,2,5,11,13,15,17], "C":[4,6,7,7,11,18,23,26]},
        "V": {"A":[0,1,1,3,5,7,7,10], "B":[1,2,3,3,5,5,6,9], "C":[-2,0,0,1,2,3,4,8]},
    }


def cases(version):
    method = "mode" if version=="1.8.0" else "method"
    return [
        ("mannwhitneyu","A,B",{},{}),
        ("mannwhitneyu","B,A",{"alternative":"greater","calculation":"asymptotic","continuity":"false"},
                                {"alternative":"greater","method":"asymptotic","use_continuity":False}),
        ("mannwhitneyu","A,B",{"calculation":"exact"},{"method":"exact"}),
        ("levene","A,B,C",{},{}),
        ("levene","A,B,C",{"center":"trimmed","proportion-to-cut":".125"},{"center":"trimmed","proportiontocut":.125}),
        ("ttest-ind","A,B",{},{}),
        ("ttest-ind","A,C",{"equal-variance":"false","alternative":"less"},{"equal_var":False,"alternative":"less"}),
        ("ttest-rel","A,B",{},{}),
        ("ttest-rel","B,A",{"alternative":"greater"},{"alternative":"greater"}),
        ("f-oneway","A,B,C",{},{}),
        ("kruskal","A,B,C",{},{}),
        ("wilcoxon","A,B",{},{}),
        ("wilcoxon","B,A",{"calculation":"asymptotic","zero-method":"pratt","continuity":"true","alternative":"greater"},
                           {method:"approx","zero_method":"pratt","correction":True,"alternative":"greater"}),
        ("wilcoxon","A,B",{"calculation":"exact","zero-method":"zsplit"},{method:"exact","zero_method":"zsplit"}),
    ]


def write_input(path, data):
    with path.open("x",newline="",encoding="utf8") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["feature","group","sample","value"])
        for feature,groups in data.items():
            for group,values in groups.items():
                idx=range(len(values)-1,-1,-1) if group=="B" else range(len(values))
                for i in idx:
                    w.writerow([feature,group,f"{i:03d}",values[i]])


def run_test(jar, script, version, where, source, name, groups, option):
    cmd=["--input",str(source),"--method",name,"--groups",groups,"--reference-version",version]
    for k,v in option.items():cmd.extend(["--"+k,v])
    if jar is None:
        where.mkdir()
        cmd=[sys.executable,"-B",str(script)]+cmd
    else:
        cmd=["java","-jar",str(jar),"scipy-stats","test","--python",sys.executable,"--out",str(where)]+cmd+["--no-config","--no-log"]
    return subprocess.run(cmd,cwd=where.parent if jar else where,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)


def check(args):
    import scipy
    import scipy.stats as stats
    pin=scipy.__version__;root=args.out.resolve();root.mkdir()
    first=dataset();expression=root/"values.tsv";write_input(expression,first)
    methods={"ttest-ind":stats.ttest_ind,"ttest-rel":stats.ttest_rel,"f-oneway":stats.f_oneway}
    method_coverage=set();case_results=[]
    for i,(name,g,option,direct_options) in enumerate(cases(pin),1):
        path=root / f"case-{i:02d}-{name}"
        r=run_test(args.jar,args.script,pin,path,expression,name,g,option)
        if r.returncode:
            raise RuntimeError(f"{name} {r.returncode}: {r.stdout[-1000:]} "+((path/"warnings.txt").read_text() if (path/"warnings.txt").is_file() else ""))
        with (path/"tests.tsv").open() as f:records=list(csv.DictReader(f,delimiter="\t"))
        assert [line["feature"] for line in records]==list(first)
        fun=methods[name] if name in methods else getattr(stats,name)
        compare=0
        for row in records:
            values=first[row["feature"]]
            # Independent rank tests use the original subject order; unpaired policy ignores input order.
            vec=[values[k] for k in g.split(",")]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                result=fun(*vec,**direct_options)
            for value,ref in [(row["statistic"],result.statistic),(row["p_value"],result.pvalue)]:
                assert math.isclose(float(value),ref,abs_tol=2e-13,rel_tol=2e-13),(name,value,ref)
                compare+=1
        with (path/"group-counts.tsv").open() as f:counts=list(csv.DictReader(f,delimiter="\t"))
        assert all(x["used"]=="8" for x in counts) and len(counts)==len(g.split(","))*len(first)
        runtime=json.loads((path/"runtime.json").read_bytes())
        assert runtime["scipy"]==pin and runtime["passed_kwargs"]==direct_options
        method_coverage.add(name)
        case_results.append({"method":name,"groups":g.split(","),"options":option,"values_checked":compare,
                             "source_warnings":sum(1 for _ in (path/"diagnostics.tsv").read_text().splitlines()[1:])})
    values=dataset();values["U"]["B"][3]=None
    q=root/"missing.tsv";write_input(q,values)
    missing_result=run_test(args.jar,args.script,pin,root/"omitted",q,"ttest-rel","A,B",{"missing":"omit"})
    assert missing_result.returncode==0,missing_result.stdout
    with (root/"omitted/group-counts.tsv").open() as f:omitted=list(csv.DictReader(f,delimiter="\t"))
    assert all(r["used"]=="7" for r in omitted if r["feature"]=="U")
    paired_ref=stats.ttest_rel([v for i,v in enumerate(values["U"]["A"]) if i!=3],
                              [v for i,v in enumerate(values["U"]["B"]) if i!=3])
    with (root/"omitted/tests.tsv").open() as f:out=next(csv.DictReader(f,delimiter="\t"))
    assert math.isclose(float(out["statistic"]),paired_ref.statistic,rel_tol=2e-13)
    assert math.isclose(float(out["p_value"]),paired_ref.pvalue,rel_tol=2e-13)
    fail=run_test(args.jar,args.script,pin,root/"failed",q,"ttest-rel","A,B",{})
    assert fail.returncode==2
    with (root/"failed/tests.tsv").open() as f: statuses={r["feature"]:r["status"] for r in csv.DictReader(f,delimiter="\t")}
    assert statuses=={"U":"failed","V":"ok"}
    bad=run_test(args.jar,args.script,pin,root/"unrelated-option",q,"kruskal","A,B,C",{"alternative":"less"})
    assert bad.returncode==2 and not (root/"unrelated-option/tests.tsv").exists()
    constant=dataset()
    constant["U"]={g:[1]*len(v) for g,v in constant["U"].items()}
    constant_path=root/"constant.tsv";write_input(constant_path,constant)
    decision=run_test(args.jar,args.script,pin,root/"original-exception",constant_path,"kruskal","A,B,C",{})
    assert decision.returncode==2
    with (root/"original-exception/diagnostics.tsv").open() as f:
        genuine=[row for row in csv.DictReader(f,delimiter="\t") if row["feature"]=="U" and row["source"]=="ValueError"]
    assert len(genuine)==1 and "identical" in genuine[0]["message"].lower()
    with (root/"original-exception/tests.tsv").open() as f:
        assert {r["feature"]:r["status"] for r in csv.DictReader(f,delimiter="\t")}=={"U":"failed","V":"ok"}
    short=root/"short.tsv"
    write_input(short,{"single":{"A":[1.0],"B":[2.0]}})
    undefined=run_test(args.jar,args.script,pin,root/"undefined",short,"ttest-rel","A,B",{})
    assert undefined.returncode==0
    with (root/"undefined/tests.tsv").open() as f:
        row=next(csv.DictReader(f,delimiter="\t"))
    assert row["status"]=="undefined" and math.isnan(float(row["p_value"]))
    other_pin="1.8.0" if pin!="1.8.0" else "1.11.4"
    skipped=run_test(args.jar,args.script,other_pin,root/"wrong-runtime",expression,"mannwhitneyu","A,B",{})
    assert skipped.returncode==3 and not (root/"wrong-runtime/tests.tsv").exists()
    report={"original_constant_kruskal_exit":decision.returncode,"original_constant_kruskal_error":genuine[0]["message"],
            "source_undefined_result_status":row["status"],"mismatched_runtime_exit":skipped.returncode,"status":"passed","scipy":pin,"jar_sha256":hashlib.sha256(args.jar.read_bytes()).hexdigest() if args.jar else None,
            "methods":sorted(method_coverage),"direct_parameter_cases":case_results,"test_results_checked":2*len(case_results),
            "statistics_and_p_values_checked":sum(x["values_checked"] for x in case_results),"missing_paired_source_values_checked":2,
            "partial_failure_statuses":statuses,"invalid_method_option_exit":bad.returncode}
    (root/"COMPARISON.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf8")


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    group=a.add_mutually_exclusive_group(required=True)
    group.add_argument("--jar",type=Path)
    group.add_argument("--script",type=Path)
    a.add_argument("--out",type=Path,required=True)
    args=a.parse_args()
    if args.jar: args.jar=args.jar.resolve()
    if args.script: args.script=args.script.resolve()
    check(args)
