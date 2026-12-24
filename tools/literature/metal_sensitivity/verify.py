# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate named METAL holdouts from a packaged JAR, archived runs and base R."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import zipfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "metal_native"))
import check as original
import check_overlap as overlap
from check import require, sha, table, unique


def read(file):
    with file.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(file, rows):
    with file.open("x", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def invoke(args, directory, name, scheme, extra, code=0):
    out = directory / name
    cmd = [args.java, "-jar", args.jar, "metal-native", "--scheme", scheme,
           "--cohorts", "cohorts.tsv", "--out", out, *extra]
    proc = subprocess.run(cmd, cwd=directory, capture_output=True)
    require(proc.returncode == code, f"{directory.name} {name} exit {proc.returncode} {proc.stderr[-750:]}")
    require(json.loads((out / "analysis-status.json").read_text())["exit_code"] == code, "Status")
    if code:
        token = "FAIL2" if code == 2 else "SKIP3"
        require(token.encode() in proc.stderr and token in (out / "WARNINGS.md").read_text(encoding="utf8")
                and not list(out.rglob("*.tsv")), f"Review {name} diagnostics or partial output")
    return out


def archive_case(args, archive, case):
    root = args.out / case
    root.mkdir()

    def content(key):
        return archive.read(f"bundle-views/{case}/{key}")

    def settings(key):
        return {r["key"]: r["value"] for r in table(content(key), ["key", "value"])}

    request = settings("REQUEST.tsv")
    complete = settings("COMPLETED.tsv")
    require(request["executable_sha256"] == original.ORIGINAL_SHA256
            and request["release"] == "2020-05-05" and request["heterogeneity"] == "ON"
            and complete["result_admitted"] == "true", case + " source")
    scheme = request["scheme"].lower()
    shared = request["overlap"] == "ON"
    frequency = request["frequency"] == "ON"
    post = request["post_genomic_control"].lower()
    files = table(content("inputs/STUDIES.tsv"), ["study", "file", "genomic_control"])
    require([r["file"] for r in files] == ["0000.tsv", "0001.tsv"], case + " files")
    data, controls = [], []
    for study in files:
        b = content("inputs/" + study["file"])
        (root / study["file"]).write_bytes(b)
        data.append(table(b, original.INPUT))
        gc = study["genomic_control"]
        controls.append({"ON": "auto", "OFF": "off"}.get(gc, gc))
    # Perturb the full analysis, then remove the artificial middle cohort.
    # An index error changes direction, controls or estimates in the restricted result.
    added = [original.INPUT]
    for i, row in enumerate(data[0]):
        row = dict(row)
        if scheme == "stderr":
            row["EFFECT"] = str(.013 * (1+i % 5))
        else:
            row["EFFECT"] = "+" if i % 3 else "-"
            row["PVALUE"] = str(.53 + (i % 17)/100)
        added.append([row[k] for k in original.INPUT])
    write(root / "extra.tsv", added)
    write(root / "cohorts.tsv", [["analysis","cohort","file","gc"],
                                  [case,"A","0000.tsv",controls[0]], [case,"extra","extra.tsv","off"],
                                  [case,"B","0001.tsv",controls[1]]])
    write(root / "exclude.tsv", [["analysis","panel","exclude"], [case,"original","extra"]])
    cmd = ["--exclusions","exclude.tsv","--post-gc",post,"--overlap",request["overlap"].lower()]
    out = invoke(args,root,"fit",scheme,cmd)
    panel = out / "analysis-1/panel-1"
    full = out / "analysis-1/full"
    roster = [r for r in read(out / "membership.tsv") if r["panel"] == "original"]
    require([r["cohort"] for r in roster] == ["A","B"] and [r["gc"] for r in roster] == controls, "Order")
    require([r["sha256"] for r in roster] == [sha(root / f["file"]) for f in files], "Study hashes")
    primary = unique(read(panel / "primary.tsv"))
    require(len(primary) == int(complete["markers"]), case + " marker coverage")
    require((full / "primary.tsv").read_bytes() != (panel / "primary.tsv").read_bytes(), "Refit required")
    fit_gc = read(panel / "control.tsv")
    require([r["requested"] for r in fit_gc[:2]] == controls, case + " control remap")
    lambdas = [float(row["applied_lambda"]) for row in fit_gc[:2]]
    boundary = original.rounding_boundary(data, lambdas) if case == "automatic-gc-samplesize" else None

    def archived(stage):
        folder = "stages/" + stage + "/"
        require(settings(folder + "PROCESS-FINISHED.tsv")["exit_code"] == "0", case + " failed run")
        columns = original.original_header(scheme,frequency,stage == "post-gc",stage == "primary" and post != "off")
        if shared and stage == "primary":
            columns.insert(columns.index("Zscore")+1,"N")
        return unique(table(content(folder + "result1.tbl"),columns))

    reference = archived("primary")
    result = dict(scheme=scheme, overlap=shared, gc=controls, post_gc=post,
                  primary=original.compare_reference(reference,primary,scheme,False,boundary))
    secondary = {}
    require((panel / "post-gc.tsv").exists() == (post != "off"), case + " post-GC")
    if post != "off":
        secondary = unique(read(panel / "post-gc.tsv"))
        result["post"] = original.compare_reference(archived("post-gc"),secondary,scheme,True)
    if shared:
        a,b = (overlap.signed_scores(rows,frequency) for rows in data)
        require(a.keys() == b.keys() and len(a) == 2000, "Overlap fit population")
        paired = {k:(a[k],b[k]) for k in a}
        fit, rho = overlap.verify_bin(read(panel / "overlap.tsv"),
                                      content("stages/primary/original.stdout").decode(),paired)
        result["rho"] = rho
        result["frequency_below_minimum"] = overlap.verify_values(
            paired,primary,reference,secondary,fit["rho"],frequency)
        require(len(read(full / "overlap.tsv")) > len(read(panel / "overlap.tsv")), "Re-estimate overlap")
    return result


def reference_case(args, scheme):
    root = args.out / scheme
    root.mkdir()
    plan = [["analysis","cohort","file","gc"]]
    for i in range(6):
        for trait, count in [("T2",6),("T1",4)]:
            if i >= count:
                continue
            file = trait + "-" + str(i) + ".tsv"
            plan.append([trait, "C"+str(i), file, (1,1.14,.97,2,1.1,1.2)[i]])
            data = [original.INPUT]
            for j in range(95):
                # Include single-cohort markers, structural missingness, allele swaps and reversals.
                if (j < count and j != i) or (j >= count and (j + i) % 7 == 0):
                    continue
                swap = (2*i+j) % 3 == 0
                b = math.sin((j+1)*(i+1) + count) * .27
                f = .2 + ((i+3*j) % 11) * .015
                se = .07 + (i+j) % 9 * .003
                effect, p, error = b, "-", se
                if scheme == "samplesize":
                    effect, p, error = "+" if b > 0 else "-", math.erfc(abs(b/se)/math.sqrt(2)), "-"
                data.append([f"rs{j}", "C" if swap else "A", "A" if swap else "C",
                             effect,p,900+127*i+j,error,f,"+"])
            write(root / file,data)
    write(root / "cohorts.tsv",plan)
    subprocess.run([args.rscript,"--vanilla",HERE / "compare.R",root,scheme],cwd=root,check=True)
    ref = {(r["analysis"],r["panel"],r["MarkerName"]):r for r in read(root / "reference.tsv")}
    out = invoke(args,root,"fit",scheme,["--leave-one-out","true"])
    count = omitted = reversals = 0
    errors = {}
    observed = set()

    def compare(row, key, value):
        nonlocal count
        if value == "NA":
            require(row[key] == value, key + " missing")
            return
        a,b = float(row[key]),float(value)
        require(math.isfinite(a) and math.isclose(a,b,rel_tol=2e-11,abs_tol=2e-11), f"{key} {a} != {b}")
        errors[key] = max(errors.get(key,0),abs(a-b))
        count += 1

    runs = read(out / "runs.tsv")
    require(len(runs) == 12, "Full and leave-one-out analyses")
    for row in runs:
        folder = out / row["directory"]
        trait,panel = row["analysis"],row["panel"]
        for marker,value in unique(read(folder / "primary.tsv")).items():
            k = (trait,panel,marker)
            require(k not in observed, "Duplicate primary")
            observed.add(k)
            for col,x in ref[k].items():
                if col not in ("analysis","panel","MarkerName"):
                    compare(value,col,x)
        if panel == "full":
            continue
        changes = unique(read(folder / "comparison.tsv"))
        require(len(changes)==95, "Incomplete comparison")
        for marker,item in changes.items():
            full = ref[trait,"full",marker]
            restricted = ref.get((trait,panel,marker))
            if restricted is None:
                require(item["status"]=="OMITTED_ONLY" and item["delta_z"]=="NA"
                        and item["retained_cohorts"]=="0", "Omitted marker")
                omitted += 1
                continue
            require(item["status"]=="RETAINED","Unexpected status")
            for source,target in [("Zscore","z"),("Effect","effect"),("log10P","log10P")]:
                delta = "NA" if full[source]=="NA" else float(restricted[source])-float(full[source])
                compare(item,"delta_"+target,delta)
            reversal = float(full["Zscore"])*float(restricted["Zscore"]) < 0
            require(item["sign_change"] == str(reversal).lower(),"Sign comparison")
            reversals += int(reversal)
    require(observed == set(ref) and omitted == 10 and reversals > 0, "Reference coverage")
    return dict(fits=len(runs),primary_rows=len(observed),numeric_fields=count,
                omitted_only=omitted,sign_changes=reversals,max_abs=errors)


def negatives(args):
    root = args.out / "admission"
    root.mkdir()
    write(root/"one.tsv",[original.INPUT,["v","A","C",.4,"-",10,.2,.3,"+"]])
    write(root/"cohorts.tsv",[["analysis","cohort","file"],["T1","A","one.tsv"],["T2","B","missing.tsv"]])
    invoke(args,root,"missing-later","stderr",[],3)
    write(root/"exclusions.tsv",[["analysis","panel","exclude"],["T2","subset","unknown"]])
    invoke(args,root,"unknown","stderr",["--exclusions","exclusions.tsv"],2)
    invoke(args,root,"empty","stderr",["--leave-one-out","true"],2)
    invoke(args,root,"missing-map","stderr",["--frequency-map","absent","--frequency-cohort","A"],3)
    return {"missing-later":3,"unknown":2,"empty":2,"missing-map":3}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("java","rscript","jar","out"):
        p.add_argument("--"+key,type=Path,required=True)
    args = p.parse_args()
    for key in vars(args):
        setattr(args,key,getattr(args,key).resolve())
    for file in (args.java,args.rscript,args.jar,original.ARCHIVE):
        if not file.is_file():
            raise FileNotFoundError(file)
    require(sha(original.ARCHIVE)==original.ARCHIVE_SHA256,"Changed archive")
    args.out.mkdir()
    checks = {}
    with zipfile.ZipFile(original.ARCHIVE) as archive:
        for case in (*original.CASES,*overlap.CASES):
            checks[case] = archive_case(args,archive,case)
    independent = {s:reference_case(args,s) for s in ("stderr","samplesize")}
    report = dict(original_binary=original.ORIGINAL_SHA256,archive=original.ARCHIVE_SHA256,
                  archived_refits=checks,base_R=independent,negative=negatives(args),study_reproduction=False)
    (args.out / "comparison.json").write_text(json.dumps(report, indent=2)+"\n",encoding="utf8")
    print("Compared",len(checks),"restricted fits with original METAL and 24 fits with base R.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as error:
        print("SKIP3. Restore the missing local prerequisite.",error,file=sys.stderr)
        sys.exit(3)
    except (ValueError,OSError,KeyError,subprocess.CalledProcessError,zipfile.BadZipFile) as error:
        print("FAIL2. Check the inputs and source versions. Use a fresh directory.",error,file=sys.stderr)
        sys.exit(2)
