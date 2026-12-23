"""Check native filtering against edgeR on two human count matrices and controlled boundary cases."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
REFS = HERE.parents[2] / "docs/literature/edger-filter/REFERENCES.json"
GEO = "GSE222365_counts_{}_study.txt.gz"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.reader(f, delimiter="\t")


def write(path, header, data):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(data)


def case(root, name, rule):
    folder = root / name
    folder.mkdir()
    (folder / "rule.txt").write_text(rule+"\n", encoding="ascii")
    return folder


def study(root, source):
    refs = json.loads(REFS.read_bytes())["members"]
    for cohort, width in (("expanded",48),("pilot",10)):
        path = source / GEO.format(cohort)
        check(sha(path) == refs[path.name]["sha256"], "Check original GEO file " + str(path))
        for name, rule in [(cohort,"p237"),(cohort+"-edge","filterByExpr")]:
            dest = case(root, name, rule)
            with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
                fields = csv.reader(f, delimiter="\t")
                first, *samples = next(fields)
                check(first == "gene" and len(samples) == width, "GEO count header changed")
                write(dest / "counts.tsv", ["feature_id",*samples], fields)
            if name == "expanded-edge":
                # A grouping control for edgeR, independent of the P237 expression threshold.
                groups = []
                for sample in samples:
                    label = sample.split("_")[1][:3]
                    check(label in ("par","dis"), "Unknown group")
                    groups.append([sample,label])
                write(dest / "groups.tsv", ["sample_id","group"], groups)


def controls(root):
    # P182 reported three thresholds. Compare the text and grouped default at the
    # pre-outlier sample sizes, with known equal effective libraries.
    samples = ["S"+str(i) for i in range(516)]
    for rule in ("p182","filterByExpr"):
        dest = case(root,"cartilage-"+rule,rule)
        write(dest / "counts.tsv", ["feature_id",*samples],
              (["pass"+str(k)] + [10]*k + [0]*(516-k) for k in (157,158,167,168,169,170,171,172)))
        if rule == "filterByExpr":
            write(dest / "groups.tsv", ["sample_id","group"],
                  ([s,"high" if j < 240 else "low"] for j,s in enumerate(samples)))
            write(dest / "libraries.tsv", ["sample_id","library_size"], ([s,1000000] for s in samples))

    # Deterministic integer, fractional, zero and exact-boundary controls.
    samples = ["S"+str(i) for i in range(12)]
    counts = [["k"+str(k)]+[5]*k+[0]*(12-k) for k in range(13)]
    counts += [["v"+str(k)]+[((k+7)*(j+3)+k*k) % 89 / 5 for j in range(12)]
               for k in range(89)]
    counts += [["premerge",2,0,0,0,2,0,0,0,2,0,0,0],
               ["postmerge",1,1,1,1,1,1,1,1,1,1,1,1]]
    for name in ("p104","p183","p212","p237","sum","custom","design","alias","full"):
        rule = "filterByExpr" if name in ("custom","design","alias","full") else name
        dest = case(root,name,rule)
        write(dest / "counts.tsv", ["feature_id",*samples], counts)
        if name == "p183":
            write(dest / "tpm.tsv", ["feature_id",*samples],
                  ([row[0]]+[(j+i)%4/10 for j in range(12)] for i,row in enumerate(counts)))
        if name in ("sum","p237"):
            write(dest / "replicates.tsv", ["sample_id","replicate_id"],
                  ([s,"R"+str(4-j%4)] for j,s in enumerate(samples)))
        if name in ("p237","custom","design","alias","full"):
            write(dest / "libraries.tsv", ["sample_id","library_size"],
                  ([s,1000000 if name == "p237" else 750000+40000*j] for j,s in enumerate(samples)))
        if name in ("design","alias","full"):
            values = []
            for j, sample in enumerate(samples):
                row = [j % 3 - 1, j//3]
                if name == "alias":
                    row = [1,row[0],0,2*row[0],row[1]]
                if name == "full":
                    row = [int(k == j) for k in range(12)]
                values.append([sample,*row])
            write(dest / "design.tsv", ["sample_id"] + ["V"+str(k) for k in range(len(row))], values)



def normalized(folder, args):
    request = dict(schema_version=1,mode="RUN",edition="4.10.7",counts="native/counts.tsv",
                   transform="LOG_CPM",method="TMM",normalized_library_sizes=True,prior_count=2,out="tmm")
    (folder/"request.json").write_text(json.dumps(request)+"\n",encoding="utf-8")
    for mode,target in [("--request","request.json"),("--verify","tmm")]:
        p = subprocess.run([args.java,"-jar",str(args.jar.resolve()),"edger-normalize",mode,target],
                           cwd=folder,capture_output=True,timeout=180)
        check(p.returncode == 0,(p.stdout,p.stderr))
    fields = table(folder/"factors.tsv")
    output = table(folder/"tmm"/"normalization.tsv")
    check(next(fields) == next(output)[:3],"Factor columns")
    nf = []
    for left,right in zip(fields,output,strict=True):
        check(left[0] == right[0] and float(left[1]) == float(right[1]),"Library size or ID")
        nf.append(abs(float(left[2])-float(right[2])))
    fields = table(folder/"log.tsv")
    output = table(folder/"tmm"/"expression.tsv")
    expected = next(fields)
    check(expected == next(output) and len(expected) == len(nf)+1,"Log-CPM sample columns")
    count = genes = 0
    peak = 0.0
    for left,right in zip(fields,output,strict=True):
        check(left[0] == right[0] and len(left) == len(expected),"Log-CPM feature or width")
        genes += 1
        for a,b in zip(left[1:],right[1:],strict=True):
            diff = abs(float(a)-float(b))
            check(math.isfinite(diff),"Nonfinite log-CPM")
            peak = max(peak,diff)
            count += 1
    check(max(nf) < 1e-10 and peak < 1e-9,(max(nf),peak))
    return dict(sample_factors=len(nf),genes=genes,log_cpm_values=count,
                max_factor_error=max(nf),max_log_cpm_error=peak,
                tables={p.name:sha(p) for p in sorted((folder/"tmm").glob("*.tsv"))})


def verify(folder, args):
    rule = (folder / "rule.txt").read_text().strip()
    op = "sum-tech-reps" if rule == "sum" else "filter"
    cmd = [args.java,"-jar",str(args.jar.resolve()),"edger-normalize",op,"--counts","counts.tsv",
           "--out","native"]
    if rule != "sum":
        cmd.extend(["--rule",rule])
    for name in ("design","groups","tpm","replicates","libraries"):
        if (folder / (name+".tsv")).exists():
            cmd.extend(["--"+name,name+".tsv"])
    if folder.name == "custom":
        cmd.extend(["--min-count","4","--min-total-count","18","--large-n","3","--min-prop","0.4"])
    proc = subprocess.run(cmd, cwd=folder, capture_output=True, timeout=180)
    check(proc.returncode == 0, (folder.name,proc.stderr))
    output = folder / "native"
    source = table(folder / "counts.tsv")
    header = next(source)
    oracle = table(folder / "expected.tsv")
    next(oracle)
    decisions = table(output / "filter.tsv") if rule != "sum" else None
    if decisions:
        next(decisions)
    actual = table(output / "counts.tsv")
    columns = next(actual)
    merged = None
    if (folder / "merged.tsv").exists():
        merged = table(folder / "merged.tsv")
        header = next(merged)
    check(header == columns, "Output sample names or order changed")
    maximum = 0
    if (folder / "hat.tsv").exists():
        h = table(folder / "hat.tsv")
        observed = table(output / "samples.tsv")
        next(h)
        next(observed)
        for (sample,value), row in zip(h,observed,strict=True):
            check(row[0] == sample, "Wrong design row")
            maximum = max(maximum,abs(float(value)-float(row[-1])))
        check(maximum < 1e-12, "Leverage differs from stats::hat")
    checked = retained = 0
    required = None
    for row,(gene,keep,total) in zip(source,oracle,strict=True):
        checked += 1
        check(row[0] == gene and keep in ("TRUE","FALSE"), "Bad reference order")
        if decisions:
            label, flag, qualifying, minimum, coverage, count, total_pass, cutoff = next(decisions)
            check(label == gene and flag == keep.lower(), (folder.name,gene,"keep"))
            check(math.isclose(float(count),float(total),rel_tol=2e-14), "Total count "+gene)
            required = float(minimum)
        if keep == "TRUE":
            retained += 1
            expected = next(merged) if merged else row
            actual_row = next(actual)
            check(expected[0] == actual_row[0] == gene, "Changed result order")
            check(all(math.isclose(float(v),float(w),rel_tol=2e-14) for v,w in
                      zip(expected[1:],actual_row[1:],strict=True)), "Count mismatch "+gene)
    for stream in (actual,decisions,merged):
        check(stream is None or next(stream,None) is None, "Trailing data")
    if folder.name.startswith(("expanded","pilot")):
        check(checked == 57907, "Incomplete source coverage")
    return dict(rule=rule,features=checked,kept=retained,output_samples=len(columns)-1,
                required=required,max_hat_error=maximum,
                tables={p.name:sha(p) for p in sorted(output.glob("*.tsv"))})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    for option in ("jar","sources","out"):
        parser.add_argument("--"+option,type=Path,required=True)
    args = parser.parse_args()
    args.out.mkdir()
    study(args.out,args.sources)
    controls(args.out)
    subprocess.run([args.rscript,"--vanilla",HERE/"reference.R",args.out.resolve()],check=True,timeout=300)
    cases = {path.name:verify(path,args) for path in sorted(args.out.iterdir()) if path.is_dir()}
    check(len(cases) == 15, "Missing cases")
    for name in ("expanded","pilot"):
        result = normalized(args.out / name,args)
        check(result["genes"] == cases[name]["kept"],"Different TMM sample universe")
        cases[name]["normalization"] = result
        both = only_study = only_edge = neither = 0
        study_rows = table(args.out/name/"native/filter.tsv")
        edge_rows = table(args.out/(name+"-edge")/"native/filter.tsv")
        next(study_rows)
        next(edge_rows)
        for a,b in zip(study_rows,edge_rows,strict=True):
            check(a[0] == b[0],"Inconsistent gene order")
            if a[1] == "true":
                if b[1] == "true":
                    both += 1
                else:
                    only_study += 1
            elif b[1] == "true":
                only_edge += 1
            else:
                neither += 1
        cases[name]["overlap"] = dict(both=both,p237_only=only_study,edge_only=only_edge,neither=neither)
    report = {"jar_sha256":sha(args.jar),"cases":cases}
    (args.out/"checked.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n",encoding="utf-8")
