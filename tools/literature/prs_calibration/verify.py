# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the P191 workflow against the authors' published R function and dplyr steps."""
import argparse
import csv
import hashlib
import json
import math
import random
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
NOTEBOOK = "93c268d9dfe41e6d6faaa8f1fd718b1708b3d4e091f451469054e9c27d91b638"
CELL = {
    59: "d6904c8291ab8078531cc641331494663c1895ebd77fa51521b4e5936e124300",
    62: "815b3242460048b029d8138945f1eeb0d786abfa2d61ec46e83c9e30dac1162e",
    97: "c639fa5e5300837461fa014827d9a1fc2d3b27aee54647b984993d98f294ad20",
}
TRAITS = ["asthma", "ckd", "coronary_heart_disease", "hypercholesterolemia",
          "breast_cancer", "prostate_cancer"]
PCS = [f"PC{i}" for i in range(1,16)]
RAW = [t + "_pgs_uncalibrated" for t in TRAITS]


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def write(path, header, data, delimiter="\t"):
    with path.open("x",encoding="utf8",newline="") as handle:
        w = csv.writer(handle,delimiter=delimiter,lineterminator="\n")
        w.writerow(header)
        w.writerows(data)


def table(path):
    with path.open(encoding="utf8",newline="") as handle:
        return list(csv.DictReader(handle,delimiter="\t"))


def fixture(folder, n=513, scale=1., ties=False, uneven=False):
    """Generate synthetic scores whose conditional means and spreads both depend on PCs."""
    folder.mkdir()
    gen = random.Random(4191)
    data = []
    for i in range(n):
        sex = "Other" if i%91==4 else ("Female" if i%2==0 else "Male")
        x = [gen.gauss(0,1) for _ in PCS]
        scores, cases = [], []
        for j in range(6):
            mean = .33*j+.33*x[j]-.16*x[9]
            sd = math.exp(.19*x[(j+1)%10]+.11*x[8])
            v = mean+sd*gen.gauss(0,1)
            scores.append(v)
            cases.append(int(gen.random()<1/(1+math.exp(1.6-.5*(v-mean)))))
        if i%41==17:
            cases[i%6] = "NA"
        pc = [scale*v for v in x]
        if uneven:
            # Force the default BFGS iteration limit and check the retained parameters.
            pc[:10] = [v*(.4**i) for i,v in enumerate(pc[:10])]
        if i<15:
            pc[i] = "NA"
        elif i<21:
            scores[i-15] = "NA"
        if ties and i>=26 and i%7==0:
            pc, scores = data[-1][2:17], data[-1][17:23]
        data.append([f"{i:08d}",sex,*pc,*scores,*cases])
    roster = ["person_id","sex_at_birth",*PCS]
    write(folder/"wide.tsv",roster+RAW+TRAITS,data)
    write(folder/"roster.tsv",roster+TRAITS,[r[:17]+r[23:] for r in data])
    chunk = folder/"scores"
    chunk.mkdir()
    for j, trait in enumerate(TRAITS):
        order = list(range(n))
        gen.shuffle(order)
        part = [[data[i][0],data[i][17+j],750+j] for i in order if data[i][17+j]!="NA"]
        part.append(["outside",0.,100])
        write(chunk/(trait+"_scores.csv"),["s","sum_weights","N_variants"],part,",")


def extract(notebook, folder):
    # Reject modified notebooks before extracting the three pure computations.
    buf = notebook.read_bytes()
    if hashlib.sha256(buf).hexdigest()!=NOTEBOOK:
        raise ValueError("Use the exact public notebook from the guide")
    cells = json.loads(buf)["cells"]
    src = {k:"".join(cells[k]["source"]) for k in CELL}
    if any(hashlib.sha256(s.encode()).hexdigest()!=CELL[k] for k,s in src.items()):
        raise ValueError("Study source cell changed")
    # Supply the already joined cohort. Do not execute the notebook's cloud or I/O cells.
    s = src[59]
    start = s.index("mutate(prostate_cancer = ifelse(")
    stop = s.index('select(-c("sex_at_birth"))',start) + len('select(-c("sex_at_birth"))')
    choose = "select_cohort <- function(df, na_remove_cols) {\n df %>%\n"+s[start:stop]+"\n}\n"
    s = src[97]
    deciles = s[s.index("summary_df <- df"):s.index("p <- ggplot(")]
    group = "study_bins <- function(df,disease,pgs_col) {\n"+deciles+"\nsummary_df\n}\n"
    for name,code in [("selection",choose),("model",src[62]),("bins",group)]:
        (folder/(name+".R")).write_bytes(code.encode())


def run(command, cwd, status=0):
    process = subprocess.run(command,cwd=cwd,capture_output=True,timeout=550)
    if process.returncode!=status:
        raise RuntimeError((process.returncode,process.stderr.decode(errors="replace")[-900:]))
    return process.stdout+process.stderr


def compare(folder, output):
    scores = table(output/"calibrated.tsv")
    model = table(output/"models.tsv")
    counts = {}
    for name,file,keys,metrics in [
        ("score","scores.tsv",["person_id"],[t+"_pgs" for t in TRAITS]),
        ("fit","models.tsv",["trait","used","convergence"],["loss"]),
        ("parameters","coefficients.tsv",["trait","term"],["mean","log_variance"]),
        ("deciles","deciles.tsv",["trait","decile","cases","total"],["mean_prs","prevalence","se","lower_ci","upper_ci"])]:
        actual = scores if name=="score" else table(output/file)
        control = table(folder/file)
        assert len(actual)==len(control)>0
        largest, n, missing = 0., 0, 0
        for ix,(a,b) in enumerate(zip(actual,control,strict=True)):
            for key in keys:
                assert a[key]==b[key], (name,ix,key,a[key],b[key])
            for key in metrics:
                if b[key]=="NA":
                    assert a[key]=="NA"
                    missing += 1
                    continue
                x,y = float(a[key]),float(b[key])
                assert math.isfinite(x) and math.isfinite(y)
                error = abs(x-y)
                assert error<=1e-7*(1+abs(y)), (name,ix,key,error)
                largest = max(largest,error)
                n += 1
        counts[name] = dict(rows=len(actual),checked=n,missing=missing,maximum_absolute_error=largest)
    assert len(table(output/"exclusions.tsv"))==21
    assert [s["trait"] for s in model]==TRAITS
    assert all(int(r["used"])+int(r["masked"])==len(scores) for r in model)
    assert len(table(output/"coefficients.tsv"))==66
    reference = table(folder/"models.tsv")
    counts["optimizer_count_differences"] = sum(any(r[k]!=s[k] for k in ("fn_count","gr_count"))
                                                for r,s in zip(model,reference,strict=True))
    counts["iteration_limits"] = [r["trait"] for r in model if r["convergence"]!="0"]
    if counts["iteration_limits"]:
        assert "iteration limit" in (output/"WARNINGS.md").read_text()
    return counts

def verify(args):
    parent = args.out.resolve()
    parent.mkdir()
    jar = args.jar.resolve()
    checks = {}
    flags = [args.java,"-jar",jar,"prs-validation","calibrate","--no-config","--no-log"]
    for label,n,scale,ties in [("example",513,1.,False),("ties",1237,1.,True),("small-pcs",2033,.01,False),
                              ("uneven",513,1.,False)]:
        folder = parent/label
        fixture(folder,n,scale,ties,uneven=label=="uneven")
        control = folder/"r"
        control.mkdir()
        extract(args.notebook,control)
        run([args.rscript,"--vanilla",HERE/"reference.R",control,folder/"wide.tsv"],folder)
        for layout,opts in [("wide",["--input","wide.tsv"]),
                            ("joined",["--input","roster.tsv","--score-dir","scores"])]:
            run([*flags,*opts,"--out",layout],folder)
            assert json.loads((folder/layout/"analysis-status.json").read_text())["exit_code"]==0
        a,b = folder/"wide",folder/"joined"
        same = {p.name:sha(p) for p in a.glob("*.tsv")}
        assert len(same)==5 and same=={p.name:sha(p) for p in b.glob("*.tsv")}
        checks[label] = compare(control,a)
        if label=="uneven":
            assert checks[label]["iteration_limits"]==TRAITS[1:]
        else:
            assert not checks[label]["iteration_limits"]
        checks[label]["matched_layouts"] = True
        print(label,checks[label],flush=True)

    folder = parent/"example"
    wide = folder/"wide.tsv"
    raw = table(wide)
    cases = {}
    for reason,code in [("missing",3),("duplicate",2),("constant",2),("bad-case",2),("partial",2)]:
        path = folder/(reason+".tsv")
        if code==2:
            records = [dict(s) for s in raw]
            if reason=="duplicate":
                records.append(raw[-1])
            elif reason=="constant":
                for row in records:
                    row[RAW[-1]] = "1"
            elif reason=="bad-case":
                records[30][TRAITS[0]] = "2"
            elif reason=="partial":
                for row in records:
                    row.pop(TRAITS[0])
            write(path,records[0].keys(),[r.values() for r in records])
        log = run([*flags,"--input",path,"--out",reason],folder,code)
        flag = "SKIP3" if code==3 else "FAIL2"
        assert flag.encode() in log and flag in (folder/reason/"WARNINGS.md").read_text()
        assert not list((folder/reason).rglob("*.tsv"))
        cases[reason] = flag
    validation = dict(controls=checks,checks=cases,notebook_sha256=NOTEBOOK,cell_sha256=CELL,
                      reference_sha256=sha(HERE/"reference.R"),verifier_sha256=sha(Path(__file__)),
                      historical_cohort_reproduced=False)
    (parent/"checked.json").write_text(json.dumps(dict(jar_sha256=sha(jar),validation=validation),indent=2)+"\n")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Do not disable validation assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--example",action="store_true")
    ap.add_argument("--java",default="java")
    ap.add_argument("--rscript",default="Rscript")
    ap.add_argument("--notebook",type=Path)
    ap.add_argument("--jar",type=Path)
    options = ap.parse_args()
    if options.example:
        fixture(options.out)
    elif options.jar and options.notebook:
        verify(options)
    else:
        ap.error("Use --example or supply --jar and --notebook")
