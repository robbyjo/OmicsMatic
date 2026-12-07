"""Compare the packaged MiXeR reduced-optimizer ADHD fit with its direct source call and exercise real failures."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def check(opts):
    work=opts.scratch.resolve()
    work.mkdir()
    base=opts.panel.resolve()
    refs=work/"reference with spaces"
    refs.mkdir()
    for name in ("1000G.EUR.QC.21.bim","1000G.EUR.QC.21.run4.ld","1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep1.snps"):
        (refs/name).symlink_to((base/name).resolve(strict=True))
    runtime=opts.runtime.resolve()
    trait=opts.trait.resolve()
    args={"runtime-dir":runtime, "chr2use":"21", "trait1-file":trait, "threads":"1", "seed":"123",
          "bim-file":refs/"1000G.EUR.QC.@.bim", "ld-file":refs/"1000G.EUR.QC.@.run4.ld",
          "extract":refs/"1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep1.snps"}
    absent=work/"absent"
    empty=work/"empty"
    empty.touch()
    bad_trait=work/"malformed.sumstats"
    bad_trait.write_text("unexpected columns\nrs1 10000\n")
    bad_model=work/"bad-model.json"
    bad_model.write_text('{"analysis":"bivariate","params":{}}\n')
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")

    if opts.direct is None:
        prefix=work/"original-adhd-fast-fit"
        direct=[str(runtime/"bin/python"),str(runtime/"precimed/mixer.py"),"fit1","--lib",str(runtime/"lib/libbgmg.so"),
                "--bim-file",str(base/"1000G.EUR.QC.@.bim"),"--ld-file",str(base/"1000G.EUR.QC.@.run4.ld"),
                "--chr2use","21","--trait1-file",str(trait),"--extract",str(base/"1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep1.snps"),
                "--threads","1","--seed","123","--fit-sequence","diffevo-fast","--diffevo-fast-repeats","1",
                "--randprune-n","8","--out",str(prefix)]
        with (work/"direct-console.log").open("w") as log:
            subprocess.run(direct,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=900,env=env)
        opts.direct=prefix.with_suffix(".json")

    def run(case):
        name,mode,code,expected,extra=case
        dest=work/name
        cmd=[opts.java,"-jar",str(opts.jar.resolve()),"mixer",mode]
        for k,v in dict(args,**extra,out=dest).items():
            cmd.extend(["--"+k,str(v)])
        proc=subprocess.run(cmd,capture_output=True,text=True,timeout=900,env=env)
        assert (dest/"analysis-status.json").exists(), (name,proc.returncode,proc.stderr)
        status=json.loads((dest/"analysis-status.json").read_bytes())
        assert proc.returncode==code==status["exit_code"], (name,status,proc.stderr)
        record={"status":status["status"],"exit_code":code}
        if code:
            warning=(dest/"WARNINGS.md").read_text()
            assert expected in warning and warning.strip() in proc.stderr,(name,warning)
            assert not (dest/"results.tsv").exists() and not (dest/"original").exists()
            partial=(dest/"diagnostic-original").exists()
            record.update(warning_fragment=expected, partial_original_retained=partial, result_model_admitted=False)
        else:
            obj=json.loads((dest/"original/model.json").read_bytes())
            ref=json.loads(opts.direct.read_bytes())
            for key in ("analysis","ci","params","inft_params","optimize","inft_optimize"):
                assert obj[key]==ref[key], (name,key)
            for key in ("num_snp","num_tag","sum_weights","totalhet","trait1_nval","seed","fit_sequence","randprune_n"):
                assert obj["options"][key]==ref["options"][key], (name,key)
            with (dest/"results.tsv").open() as stream:
                rows=list(csv.DictReader(stream,delimiter="\t"))
            assert len(rows)==len(obj["ci"])==6
            for r in rows:
                assert float(r["value"])==ref["ci"][r["metric"]][r["summary"]]
            record.update(original_parameters_identical=True, original_optimizers_identical=True,
                          original_ci_identical=True, source_stats=sum(len(s) for s in ref["ci"].values()),
                          decoded_reference_snps=obj["options"]["num_snp"], analyzed_tags=obj["options"]["num_tag"],
                          source_weight_sum=obj["options"]["sum_weights"], results_sha256=digest(dest/"results.tsv"),
                          source_json_sha256=digest(opts.direct))
        return name,record

    cases=[
        ("missing-trait","fit1",3,"SKIP3",{"trait1-file":absent}),
        ("missing-ld-chromosome","fit1",3,"SKIP3",{"ld-file":refs/"unknown.@.ld"}),
        ("missing-snp-list","fit1",3,"SKIP3",{"extract":absent}),
        ("missing-runtime","fit1",3,"SKIP3",{"runtime-dir":absent}),
        ("missing-shared-library","fit1",3,"SKIP3",{"lib":absent}),
        ("missing-python","fit1",3,"Unable to launch",{"python":absent}),
        ("empty-trait","fit1",2,"Expected a nonempty",{"trait1-file":empty}),
        ("duplicate-chromosome","fit1",2,"Repeated chromosome",{"chr2use":"21,21"}),
        ("invalid-model-dimension","test1",2,"Expected univariate",{"load-params":bad_model}),
        ("univariate-second-trait","fit1",2,"unsupported for this operation",{"trait2-file":trait}),
        ("missing-trait2-params","fit2",2,"trait2-params",{"trait2-file":trait,"trait1-params":opts.direct}),
        ("invalid-test-sequence","test1",2,"Unsupported --fit-sequence",{"load-params":opts.direct,"fit-sequence":"diffevo-fast"}),
        ("invalid-pruning","fit1",2,"supported range",{"randprune-r2":"1.3"}),
        ("malformed-source-gwas","fit1",2,"Original fit1 exited",{"trait1-file":bad_trait}),
        ("source-adhd-fast-fit","fit1",0,"",{"fit-sequence":"diffevo-fast","diffevo-fast-repeats":1,"randprune-n":8}),
    ]
    with ThreadPoolExecutor(max_workers=2) as pool:
        observed=dict(pool.map(run,cases))
    return {"status":"PASS","jar_sha256":digest(opts.jar),"source_release":"1.3.0","source_commit":"ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b",
            "scientific_scope":"Published public ADHD summary statistics on chromosome 21, original European reference and first SNP extraction, seed 123. One differential-evolution repetition is a diagnostic fit.",
            "trait_sha256":digest(trait),"cases":observed}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("scratch","panel","runtime","jar","trait","report"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--direct",type=Path,help="Existing independent fit using the same controls. By default run it locally.")
    p.add_argument("--java",default="java")
    o=p.parse_args()
    o.report.write_text(json.dumps(check(o),indent=2)+"\n")
