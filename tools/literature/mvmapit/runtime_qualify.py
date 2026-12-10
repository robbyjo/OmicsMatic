#!/usr/bin/env python3
"""Compare the packaged original operation with independent CRAN R calls on the author's simulation."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(cmd, env, log):
    with log.open("w") as out:
        return subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, env=env, check=False).returncode


def records(path, key):
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    ids = [r[key] for r in rows]
    assert len(ids) == len(set(ids))
    return {row[key]: row for row in rows}


def number(text):
    return math.nan if text in ("NA", "NaN") else float(text)


def main():
    parser = argparse.ArgumentParser()
    for flag in ("jar","library203","library204","deps","work","out"):
        parser.add_argument("--"+flag, required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    root = args.work.resolve()
    root.mkdir(parents=True, exist_ok=False)
    out = args.out.resolve()
    if out.exists():
        raise FileExistsError(out)
    oracle = Path(__file__).resolve().with_name("runtime_reference.R")
    jar = args.jar.resolve()
    resource.setrlimit(resource.RLIMIT_CORE,(0,resource.getrlimit(resource.RLIMIT_CORE)[1]))
    cases = [
        ("normal","normal", "-", "-", ".05","Y.tsv","trait","1e-8"),
        ("ordered","normal", "-", "-", ".05","Y-ordered.tsv","trait","1e-8"),
        ("davies","davies", "-", "-", ".05","Y.tsv","trait","1e-8"),
        ("hybrid","hybrid", "-", "-", ".5","Y.tsv","trait","1e-8"),
        ("normal-subset","normal","selected.txt","-", ".05","Y.tsv","trait","1e-8"),
        ("normal-covariate","normal","selected.txt","age_control", ".05","Y.tsv","trait","1e-8"),
        ("davies-subset","davies","selected.txt","age_control", ".05","Y.tsv","trait","1e-5"),
        ("hybrid-subset","hybrid","selected.txt","-", ".5","Y.tsv","trait","1e-8"),
        ("constant-phenotype","normal","-","-", ".05","Y.tsv","constant_trait","1e-8"),
        ("singular","normal","-","constant_cov", ".05","Y.tsv","trait","1e-8"),
        ("all-selected-constant","normal","constant.txt","-", ".05","Y.tsv","trait","1e-8"),
    ]
    results = {"jar_sha256":sha(jar),"oracle_sha256":sha(oracle),"genotype_source":"mvMAPIT::simulated_data",
               "sample_count":40,"polymorphic_background":19,"inserted_constant_variants":1,"versions":{}}
    for version, library in (("2.0.3",args.library203),("2.0.4",args.library204)):
        env = dict(os.environ, R_LIBS=str(args.deps.resolve()),R_LIBS_USER=str(library.resolve()),
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", BLIS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        r = [args.rscript,"--vanilla",str(oracle)]
        base = root / version
        base.mkdir()
        assert run(r+["prepare",str(base)],env,base/"prepare.log")==0
        score = {"cases":{},"X_sha256":sha(base/"X.tsv"),"Y_sha256":sha(base/"Y.tsv")}
        results["versions"][version]=score
        for name, method, focal, cov, cutoff, y, trait, acc in cases:
            direct = base/(name+".tsv")
            direct_log = base/(name+"-reference.log")
            direct_rc = run(r+["test",str(base),str(direct),method,focal,cov,cutoff,y,trait,acc],env,direct_log)
            dest = base/("app-"+name)
            cli = ["java","-jar",str(jar),"mvmapit","univariate-original","--genotypes",str(base/"X.tsv"),
                   "--phenotypes",str(base/y),"--trait",trait,"--out",str(dest),"--version",version,
                   "--r-library",str(library.resolve()),"--test",method,"--accuracy",acc,"--threshold",cutoff]
            if focal != "-":
                cli += ["--variants",str(base/focal)]
            if cov != "-":
                cli += ["--covariates",cov]
            rc = run(cli,env,base/(name+"-packaged.log"))
            summary = {"original_exit":direct_rc,"packaged_exit":rc}
            score["cases"][name]=summary
            if name in ("singular","all-selected-constant","constant-phenotype"):
                assert rc==2 and (dest/"WARNINGS.md").is_file() and not (dest/"results.tsv").exists(), (name,rc)
                summary["packaged_warning"]=(dest/"WARNINGS.md").read_text().strip().split("\n")[-1]
                if name=="constant-phenotype":
                    assert direct_rc==0,(name,direct_rc)
                    raw=records(direct,"id")
                    ps=[number(row["p"]) for row in raw.values() if math.isfinite(number(row["p"]))]
                    summary["original_finite_p_count"]=len(ps)
                    summary["original_finite_p_range"]=[min(ps),max(ps)] if ps else None
                else:
                    assert direct_rc!=0, (name,direct_rc)
                continue
            assert direct_rc==0 and rc==0,(name,direct_rc,rc)
            original = records(direct,"id")
            app = records(dest/"results.tsv","variant")
            assert len(original)==19 and len(app)==20 and set(app)==set(original)|{"constant"}
            ids = None if focal=="-" else set((base/focal).read_text().splitlines())
            assert app["constant"]["status"] == "monomorphic"
            fields = {"p":"p_value","PVE":"pve"}
            if version=="2.0.4":
                fields.update(VC="interaction_variance",SE="normal_se")
            else:
                assert "interaction_variance" not in next(iter(app.values()))
            max_error = {f:0.0 for f in fields}
            for variant, reference in original.items():
                row=app[variant]
                assert row["trait"]==reference["trait"]=="trait"
                assert row["status"]==("completed" if ids is None or variant in ids else "not-requested")
                for f, column in fields.items():
                    a,b=number(row[column]),number(reference[f])
                    if not math.isfinite(a) or not math.isfinite(b):
                        assert (math.isnan(a) and math.isnan(b)) or a==b,(name,variant,f,a,b)
                    else:
                        assert math.isclose(a,b,abs_tol=2e-10,rel_tol=2e-10),(name,variant,f,a,b)
                        max_error[f]=max(max_error[f],abs(a-b))
            summary.update(rows=len(app),reported=sum(row["status"]=="completed" for row in app.values()),
                           max_abs_differences=max_error,results_sha256=sha(dest/"results.tsv"))
        assert score["cases"]["normal"]["results_sha256"] == score["cases"]["ordered"]["results_sha256"]
        normal = records(base/"app-normal/results.tsv","variant")
        subset = records(base/"app-normal-subset/results.tsv","variant")
        for variant in ("snp_00068","snp_00469","snp_00917"):
            assert normal[variant]["p_value"]==subset[variant]["p_value"] and normal[variant]["pve"]==subset[variant]["pve"]
        score["focal_keeps_full_background"] = True
        score["permuted_samples_identical"] = True
        skip_dest = base/"wrong-release"
        wrong = "2.0.4" if version=="2.0.3" else "2.0.3"
        cli=["java","-jar",str(jar),"mvmapit","univariate-original","--genotypes",str(base/"X.tsv"),
             "--phenotypes",str(base/"Y.tsv"),"--trait","trait","--out",str(skip_dest),
             "--version",wrong,"--r-library",str(library.resolve())]
        assert run(cli,env,base/"wrong-release.log")==3
        assert (skip_dest/"WARNINGS.md").is_file() and not (skip_dest/"results.tsv").exists()
        score["wrong_release_exit"]=3
        print(version,"qualified",flush=True)
    results["status"]="PASS"
    out.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
