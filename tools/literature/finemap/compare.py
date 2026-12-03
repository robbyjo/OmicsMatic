"""Run from a private validation directory with benchmark_locus.R outputs, licensed releases and the packaged jar."""
import csv
import hashlib
import json
from itertools import combinations
from pathlib import Path
import struct
import subprocess
import sys

ROOT = Path.cwd()
JAR = Path(sys.argv[1]).resolve()
N = int(Path("bench.n").read_text())

def cli(*args, expected=0):
    run = subprocess.run(["java","-jar",str(JAR),"finemap",*map(str,args)], capture_output=True, text=True)
    if expected is not None and run.returncode != expected:
        raise RuntimeError(f"Unexpected exit {run.returncode}: {run.stderr[-750:]}")
    return run

def sha(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()

def bcor(path, matrix, n):
    # Independently encode the published BCOR 1.1 format with 4-byte correlations.
    rows = [s.split() for s in Path("axis").read_text().splitlines()[1:]]
    meta = bytearray()
    for index,(rsid,chrom,pos,a1,a2) in enumerate(rows):
        row = bytearray(struct.pack("<I",index+1))
        for fmt,value in (("H",rsid),("I",None),("H",chrom),("I",a1),("I",a2)):
            if value is None:
                row.extend(struct.pack("<I",int(pos)))
            else:
                data = value.encode()
                row.extend(struct.pack("<"+fmt,len(data)))
                row.extend(data)
        meta.extend(struct.pack("<I",len(row))+row)
    ld = [[float(v) for v in s.split()] for s in Path(matrix).read_text().splitlines()]
    corr = b"".join(struct.pack("<I",round((1+ld[i][j])*2**30)) for i,j in combinations(range(len(rows)),2))
    offset = 32+len(meta)
    Path(path).write_bytes(b"bcor1.1"+struct.pack("<QIIBQ",offset+len(corr),n,len(rows),1,offset)+meta+corr)

def table(file):
    rows = [row.split() for row in file.read_text().splitlines()]
    return [dict(zip(rows[0],row,strict=True)) for row in rows[1:]]

def probmap(file,key):
    return {r[key]:float(r["prob"]) for r in table(file)}

def compare(profile, source, binary, extra=()):
    version = "1.3.1" if profile=="qtl" else "1.4"
    exe = (ROOT/f"private-{version}"/f"finemap_v{version}_x86_64").resolve()
    dest = "run-"+profile
    opts = ["--bcor",source] if binary else ["--ld",source,"--ld-variants","axis"]
    package_failures = []
    for attempt in range(1,4):
        run=cli("--profile",profile,"--samples",N,"--executable",exe,"--out",dest,"--z","bench.z",*opts,*extra,expected=None)
        if run.returncode==0: break
        log=Path(dest,"default.log")
        if profile!="qtl" or run.returncode!=2 or not log.exists() or Path(dest,"results").exists():
            raise RuntimeError(run.stderr)
        diagnostic=next((s.strip() for s in log.read_text().splitlines() if "Posterior probability of configuration" in s and "is NA" in s),None)
        if diagnostic is None or attempt==3: raise RuntimeError("Failed package reference: "+run.stderr)
        package_failures.append(dict(exit=2,message=diagnostic))
        Path(dest).rename(dest+"-failed-"+str(attempt))
    answer = {}
    for cap in ([10,20] if profile=="bbj" else [10] if profile=="ukb" else [None]):
        tag = "default" if cap is None else f"cap-{cap}"
        ref = Path("reference-"+profile+"-"+tag)
        ref.mkdir()
        typ = "bcor" if binary else "ld"
        (ref/"master").write_text("z;"+typ+";snp;config;cred;log;n_samples\n../bench.z;../"+source+";ref.snp;ref.config;ref.cred;ref.log;"+str(N)+"\n")
        args = [str(exe),"--sss"]
        if cap:
            args.extend(["--n-causal-snps",str(cap),"--n-threads","1"])
        if profile=="bbj":
            args.extend(["--force-n-samples","--log"])
        if profile=="ukb":
            args.extend(["--dataset","1"])
        attempts = []
        for attempt in range(1,4):
            with (ref/f"log-{attempt}").open("wb") as log:
                run = subprocess.run([*args,"--in-files","master"],cwd=ref,stdout=log,stderr=subprocess.STDOUT)
            output=ref/"ref.snp"
            if run.returncode==0 and output.exists() and output.stat().st_size>0:
                break
            reason=(ref/f"log-{attempt}").read_text().replace("\r","\n").splitlines()
            attempts.append(dict(exit=run.returncode,last_message=next((s.strip() for s in reversed(reason) if s.strip()),"")))
            if attempt==3: raise RuntimeError("No direct reference fit: "+str(attempts))
            failed=ref/f"failed-{attempt}"
            failed.mkdir()
            for candidate in ref.glob("ref.*"):
                candidate.rename(failed/candidate.name)
        got = Path(dest,"results",tag)
        p = probmap(got/"locus.snp","rsid")
        q = probmap(ref/"ref.snp","rsid")
        assert p.keys()==q.keys() and len(p)==24
        err = max(abs(p[k]-q[k]) for k in p)
        c = probmap(got/"locus.config","config")
        d = probmap(ref/"ref.config","config")
        variation = sum(abs(c.get(k,0)-d.get(k,0)) for k in c.keys()|d.keys())/2
        cred = sorted(f.name.removeprefix("locus.") for f in got.glob("locus.cred*"))
        refcred = sorted(f.name.removeprefix("ref.") for f in ref.glob("ref.cred*"))
        if not cred or not refcred:
            raise AssertionError("Missing credible set results")
        # Search paths can differ. Compare their deterministic model scores directly
        # and report the stochastic differences in PIPs and credible set membership.
        scores=lambda file: {r["config"]:float(r["log10bf"]) for r in table(file)}
        s=scores(got/"locus.config"); t=scores(ref/"ref.config")
        common=s.keys() & t.keys()
        score_error=max(abs(s[k]-t[k]) for k in common)
        assert score_error==0 and max(c,key=c.get)==max(d,key=d.get)
        assert sum(c[k] for k in common)>.9 and sum(d[k] for k in common)>.9
        credible_diffs = {}
        for name in sorted(set(cred)&set(refcred)):
            def members(file):
                rows = [s.split() for s in file.read_text().splitlines() if s.strip() and not s.startswith("#")]
                cols = [i for i,x in enumerate(rows[0]) if x.startswith("cred")]
                assert cols
                return {row[i] for row in rows[1:] for i in cols if row[i] not in ("NA","-","0","NULL")}
            a=members(got/("locus."+name)); b=members(ref/("ref."+name))
            assert a and b and a & b
            credible_diffs[name] = dict(shared=len(a&b),package_only=len(a-b),original_only=len(b-a))
        answer[tag] = dict(variants=len(p),max_absolute_pip_difference=err,configuration_total_variation=variation,
                           package_attempts_without_results=package_failures,
                           direct_attempts_without_results=attempts,
                           package_configurations=len(c),original_configurations=len(d),shared_configuration_count=len(common),
                           maximum_common_log10bf_difference=score_error,common_top_configuration=max(c,key=c.get),
                           credible_set_members=credible_diffs,package_credible_files=cred,direct_credible_files=refcred,
                           direct_argv=args[1:]+["--in-files","master"])
    return answer

def study(gene):
    rows = list(csv.DictReader(Path(gene+".tsv").open(),delimiter="\t"))
    checks = {}
    for trait in sorted({r["trait"] for r in rows}):
        selected = [r for r in rows if r["trait"]==trait]
        args = []
        for tool in ("finemap","susie"):
            path = Path(gene+"-"+trait+"-"+tool)
            with path.open("x") as stream:
                stream.write("rsid pip\n")
                for r in (selected if tool=="finemap" else reversed(selected)):
                    stream.write(r["variant_hg38"]+" "+r[tool+"_pip"]+"\n")
            args.extend(["--"+tool+"-pips",path])
        out = Path("consensus-"+gene+"-"+trait)
        cli("consensus",*args,"--out",out)
        result = out/"results/consensus.tsv"
        code = '''a<-commandArgs(TRUE);s<-subset(read.delim(a[1]),trait==a[2]);t<-read.delim(a[3],check.names=F)
stopifnot(!anyDuplicated(t$rsid),setequal(s$variant_hg38,t$rsid));t<-t[match(s$variant_hg38,t$rsid),]
m<-pmin(s$finemap_pip,s$susie_pip);stopifnot(identical(t$above_0.9=="true",m>0.9),
all.equal(t$minimum_pip,m,tolerance=0)==TRUE);cat(length(m),sum(m>0.9))'''
        n,calls=map(int,subprocess.check_output(["Rscript","--vanilla","-e",code,gene+".tsv",trait,str(result)],text=True).split())
        checks[trait]=dict(paired_variants=n,above_0_9=calls,minimum_differences=0)
    return checks

def main():
    bcor("panel.bcor","panel.ld",N-1)
    checks = {}
    ids=[s.split()[0] for s in Path("axis").read_text().splitlines()[1:]]
    supplied=Path("supplied-susie.tsv")
    supplied.write_text("rsid pip\n"+ids[1]+" .91\n"+ids[0]+" .9\n")
    for profile,ld,binary in (("bbj","panel.bcor",True),("ukb","bench.ld",False),("qtl","qtl.ld",False)):
        checks[profile]=compare(profile,ld,binary,["--susie-pips",supplied] if profile=="qtl" else [])
    joined={r["rsid"]:r for r in csv.DictReader(Path("run-qtl/results/default/consensus.tsv").open(),delimiter="\t")}
    assert set(joined)==set(ids) and all(joined[k]["minimum_pip"]=="NA" for k in ids[2:])
    for k,s in zip(ids[:2],(.9,.91)):
        minimum=min(float(joined[k]["finemap_pip"]),s)
        assert float(joined[k]["minimum_pip"])==minimum and (joined[k]["above_0.9"]=="true")==(minimum>.9)
    assert "22 FINEMAP variants" in Path("run-qtl/WARNINGS.md").read_text()
    # A BBJ out-of-panel sample count must fail under the same-participant UKB profile.
    cli("--profile","ukb","--z","bench.z","--bcor","panel.bcor","--samples",N,"--executable",
        "private-1.4/finemap_v1.4_x86_64","--out","mismatch",expected=2)
    assert not Path("mismatch/results").exists() and "sample counts differ" in Path("mismatch/WARNINGS.md").read_text()
    cli("--profile","qtl","--z","bench.z","--ld","qtl.ld","--ld-variants","axis","--samples",N,
        "--executable","absent","--out","skipped",expected=3)
    assert not Path("skipped/results").exists() and "install.py" in Path("skipped/WARNINGS.md").read_text()
    results = dict(profiles=checks,susie_vignette_observations=N,public_consensus={gene:study(gene) for gene in ("ALDH2","ABO")},
                   package_sha256=sha(JAR),reference_sha256={gene:sha(gene+".tsv") for gene in ("ALDH2","ABO")},
                   skipped_runtime_exit=3,mismatched_panel_exit=2,integrated_consensus=dict(paired=2,missing=22))
    Path("comparison.json").write_text(json.dumps(results,indent=2)+"\n")

if __name__=="__main__":
    main()
