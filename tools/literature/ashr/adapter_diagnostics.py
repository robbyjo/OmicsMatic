"""Check actual packaged ashr exits and P244 Fisher inputs against independent stats::fisher.test calls."""
import argparse
import csv
import hashlib
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def number(value):
    return math.nan if value == "NA" else float(value)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", required=True, type=Path)
    ap.add_argument("--jar-sha", required=True)
    ap.add_argument("--study-fits", required=True, type=Path)
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--report", required=True, type=Path)
    ap.add_argument("--r-library", required=True, type=Path)
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--java", default="java")
    o = ap.parse_args()
    assert digest(o.jar) == o.jar_sha
    o.work.mkdir(parents=True, exist_ok=False)
    work = o.work
    real = o.study_fits / "platelet-input.tsv"
    bad = work / "invalid-effects.tsv"
    bad.write_text("id\tbetahat\tsebetahat\nwrong\t0\tnonsense\n", encoding="utf-8")
    missing = work / "missing"
    duplicate = work / "duplicate-counts.tsv"
    duplicate.write_text("id\ttop_in\ttop_out\tbackground_in\tbackground_out\na\t1\t2\t3\t4\na\t1\t0\t1\t3\n")
    normal = {"input": real, "rscript": o.rscript, "r-library":o.r_library}
    cases = [
        ("missing-input", "original", 3, "SKIP3", {**normal, "input":missing}),
        ("missing-R", "original", 3, "Rscript", {**normal, "rscript":missing}),
        ("missing-library", "original", 3, "R library", {**normal, "r-library":missing}),
        ("missing-prior", "original", 3, "SKIP3", {**normal, "prior-file":missing}),
        ("invalid-number", "original", 2, "Invalid number", {**normal, "input":bad}),
        ("bad-fix", "original", 2, "requires --prior-file", {**normal, "fix-g":"true"}),
        ("incompatible-preset", "original", 2, "explicit", {**normal, "method":"fdr","prior":"uniform"}),
        ("unsupported-likelihood", "original", 2, "student-t", {**normal,"mixcompdist":"normal","df":"6"}),
        ("unknown-family", "original", 2, "Unknown --mixcompdist", {**normal, "mixcompdist":"multivariate"}),
        ("duplicate-counts", "fisher", 2, "unique", {"input":duplicate}),
        ("missing-counts", "fisher", 3, "SKIP3", {"input":missing}),
        ("platelet-missing-SE", "original", 0, "row(s)", {**normal,"posterior-weights":"true"}),
    ]
    def command(op, dest, opts):
        cmd = [o.java,"-jar",str(o.jar),"ashr",op,"--out",str(dest)]
        for key, val in opts.items():
            cmd.extend(["--"+key,str(val)])
        return subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    def run_case(case):
        name, op, code, message, opts = case
        dest = work/name
        p = command(op, dest, opts)
        assert p.returncode == code and message in p.stderr, (name,p.returncode,p.stdout,p.stderr)
        status = json.loads((dest/"analysis-status.json").read_bytes())
        assert status["exit_code"] == code and (dest/"manifest.yaml").is_file()
        assert (dest/"WARNINGS.md").is_file() and message in (dest/"WARNINGS.md").read_text()
        answer = dict(exit_code=code,status=status["status"],warnings_in_stderr_and_file=True)
        if code:
            assert not any((dest/n).exists() for n in ("results.tsv","effects.tsv","fisher.tsv","prior.tsv","original"))
            answer["partial_statistics_withheld"] = True
        else:
            assert (dest/"original/fit.rds").stat().st_size and len(rows(dest/"results.tsv")) == len(rows(real))
            fitted = rows(dest/"results.tsv")
            excluded = [r for r in fitted if r["sebetahat"] == "NA"]
            assert len(excluded) == 2 and all(float(r["PositiveProb"]) == 0 for r in excluded)
            weights = {r["id"]: sum(float(v) for k,v in r.items() if k!="id") for r in rows(dest/"posterior-weights.tsv")}
            boundary_sums = [weights[r["id"]] for r in excluded]
            assert all(math.isclose(got,ref,rel_tol=1e-12) for got,ref in zip(boundary_sums,[1.7427313777051654,.2572686222948346]))
            assert "do not sum to one" in p.stderr
            before = digest(dest/"manifest.yaml")
            rerun = command(op,dest,opts)
            assert rerun.returncode == 2 and "already exists" in rerun.stderr and digest(dest/"manifest.yaml") == before
            answer.update(existing_output_protected=True,source_rows=len(fitted),boundary_rows=len(excluded),source_component_weight_sums_for_excluded_rows=boundary_sums,
                          boundary_positive_probabilities=[float(r["PositiveProb"]) for r in excluded])
        return name, answer
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = dict(pool.map(run_case,cases))
    script = work/"direct-fisher.R"
    script.write_text('''args <- commandArgs(TRUE)
d <- read.delim(args[1], check.names=FALSE, stringsAsFactors=FALSE)
rows <- lapply(seq_len(nrow(d)), function(i) {
    a <- as.numeric(unlist(d[i,c("top_in","top_out","background_in","background_out")],use.names=FALSE))
    tab <- matrix(a,nrow=2) + as.integer(args[3])
    test <- stats::fisher.test(tab,alternative="two.sided",conf.int=0.9)
    c(fisher_p=test$p.value,fisher_OR=unname(test$estimate),fisher_CI_lower=test$conf.int[1],
      fisher_CI_upper=test$conf.int[2],fisher_logOR=log(unname(test$estimate)),
      fisher_logOR_SE=if(any(tab==0)) NA_real_ else sqrt(sum(1/tab)))
})
a <- as.data.frame(do.call(rbind,rows))
for (col in names(a)) a[[col]] <- sprintf("%.17g",a[[col]])
write.table(data.frame(id=d$id,a,check.names=FALSE),args[2],sep="\\t",quote=FALSE,row.names=FALSE)
''')
    comparisons = {}
    for name in ("platelet","panglao","enrichr"):
        counts = o.study_fits/(name+"-counts.tsv")
        expected = rows(o.study_fits/(name+"-input.tsv"))
        for pseudo in [0,1]:
            key = f"{name}-plus-{pseudo}"
            dest = work/key
            cmd = command("fisher",dest,{"input":counts,"pseudocount":pseudo})
            assert cmd.returncode == 0,(key,cmd.stderr)
            compare = work/(key+"-R.tsv")
            subprocess.run([o.rscript,"--vanilla",str(script),str(counts),str(compare),str(pseudo)],check=True)
            a, b = rows(dest/"fisher.tsv"), rows(compare)
            assert [row["id"] for row in a] == [row["id"] for row in b] == [row["id"] for row in expected]
            stats = {}
            for field in b[0]:
                if field == "id":
                    continue
                finite, special, worst = 0, 0, 0.0
                for left,right in zip(a,b):
                    x,y = number(left[field]),number(right[field])
                    if math.isfinite(y):
                        assert math.isclose(x,y,rel_tol=2e-12,abs_tol=2e-13),(key,field,x,y)
                        worst = max(worst,abs(x-y))
                        finite += 1
                    else:
                        assert x==y or math.isnan(x) and math.isnan(y),(key,field,x,y)
                        special += 1
                stats[field] = dict(finite=finite,matching_nonfinite=special,maximum_absolute_difference=worst)
            if pseudo==0:
                for obs,ref in zip(rows(dest/"effects.tsv"),expected):
                    assert obs["id"] == ref["id"]
                    for col in ("betahat","sebetahat"):
                        x,y = number(obs[col]), number(ref[col])
                        assert math.isclose(x,y,rel_tol=2e-12,abs_tol=2e-13) or x==y or math.isnan(x) and math.isnan(y)
            comparisons[key] = dict(tables=len(a),fields=stats,counts_sha256=digest(counts),
                                    agrees_with_study_reference_inputs=pseudo==0)
    out = dict(status="PASS",jar_sha256=o.jar_sha,source_release="2.2-63",cases=results,
               study_fisher=comparisons,script_sha256=digest(Path(__file__)))
    o.report.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
