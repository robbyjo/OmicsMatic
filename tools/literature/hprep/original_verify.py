"""Run original HPRep through the packaged CLI and compare against source reference files."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(jar, mode, args, dest, expected=0):
    cmd = ["java","-jar",str(jar),"hprep",mode] + [str(v) for v in args] + ["--out",str(dest),"--no-config","--no-log"]
    with dest.with_suffix(".log").open("x") as out:
        code = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT).returncode
    if code != expected:
        raise ValueError(f"{mode} returned {code}; expected {expected}. Inspect {dest.name}.log")
    with (dest/"status.tsv").open() as f:
        line = next(csv.DictReader(f, delimiter="\t"))
        assert int(line["exit_code"]) == expected
    return dest


def matrix(path):
    scores = {}
    with path.open() as f:
        for row in csv.reader(f, delimiter="\t"):
            for index,val in enumerate(row[2:],1):
                scores[(row[0],row[1],"chr"+str(index))] = float(val)
    return scores


def score_check(packaged, original, expected=None):
    direct = matrix(original)
    with (packaged/"scores.tsv").open() as f:
        emitted = {(r["sample_a"],r["sample_b"],r["chromosome"]):float(r["score"])
                   for r in csv.DictReader(f,delimiter="\t")}
    assert emitted.keys()==direct.keys()
    errors = [abs(emitted[k]-direct[k]) for k in emitted]
    assert max(errors,default=0)<1e-12
    with (packaged/"tuning.tsv").open() as f:
        tuning=next(csv.DictReader(f,delimiter="\t"))
    report = dict(scores=len(emitted),pairs=len({k[:2] for k in emitted}),chromosomes=int(tuning["chromosomes"]),
                  tuning=tuning,maximum_direct_difference=max(errors,default=0))
    if expected:
        published = matrix(expected)
        assert published.keys()==emitted.keys()
        report["maximum_published_difference"]=max(abs(published[k]-emitted[k]) for k in emitted)
    return report


def small(o):
    result=o.output
    src=o.source
    roots=o.inputs
    normalized={}
    for kind, ref in [("pospoisson",roots/"samples"),("negbinom",roots/"nb")]:
        dst=run(o.jar,"original-normalize",["--reg-dir",roots/"raw","--sample","A","--script",src/"normalize_bins.R",
                   "--chromosomes",1,"--resolution",5000,"--regression",kind],result/kind)
        proof={}
        for output,baseline in [("normalized.txt","A.normalized.txt"),("information-criteria.tsv","A.AIC_BIC.txt")]:
            reference=ref/baseline
            assert sha(dst/output)==sha(reference)
            with reference.open() as f:
                proof[output]={"rows":sum(1 for _ in f)-1,"sha256":sha(reference)}
        normalized[kind]=proof
    scoreargs=["--samples",roots/"samples.tsv","--script",src/"HPRep.R","--tune-first","A","--tune-second","B",
               "--resolution",5000,"--range",60000,"--chromosomes",1,"--seed",12345]
    score=run(o.jar,"original",scoreargs,result/"scc")
    checks=score_check(score,roots/"samples/direct.results.txt")
    assert int(checks["tuning"]["smooth"])==6
    # Use genuine parsing/fit failure on a stratum containing only adjacent/zero contacts.
    bad=result/"empty-raw"
    bad.mkdir()
    for stratum in ["and","xor"]:
        lines=(roots/"raw"/("reg_raw.chr1.A."+stratum)).read_text().splitlines()
        subset=[s for s in lines[1:] if int(s.split("\t")[2])<=1]
        (bad/("reg_raw.chr1.A."+stratum)).write_text("\n".join([lines[0]]+subset)+"\n")
    probes=[
        ("missing-source","original",dict(zip(scoreargs[::2],scoreargs[1::2]))|{"--script":result/"absent.R"},3),
        ("wrong-source","original",dict(zip(scoreargs[::2],scoreargs[1::2]))|{"--script":src/"normalize_bins.R"},3),
        ("missing-r","original",dict(zip(scoreargs[::2],scoreargs[1::2]))|{"--rscript":result/"absent-R"},3),
        ("unsupported-2kb","original",dict(zip(scoreargs[::2],scoreargs[1::2]))|{"--resolution":2000},2),
        ("missing-tuning-sample","original",dict(zip(scoreargs[::2],scoreargs[1::2]))|{"--tune-first":"absent"},2),
        ("empty-regression","original-normalize",{"--reg-dir":bad,"--sample":"A","--script":src/"normalize_bins.R",
            "--chromosomes":1,"--resolution":5000},2),
    ]
    failures=[]
    for label,mode,opts,code in probes:
        dest=run(o.jar,mode,[v for pair in opts.items() for v in pair],result/label,expected=code)
        message=(dest/"WARNINGS.md").read_text()
        assert ("SKIP3." if code==3 else "FAIL2.") in message
        assert message.split("\n\n",1)[1].strip() in dest.with_suffix(".log").read_text()
        failures.append(dict(probe=label,exit=code,visible_warning=True))
    return dict(regression=normalized,numerical_scores=checks,failures=failures)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--expected-jar-sha256",required=True)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--inputs",type=Path,required=True)
    p.add_argument("--out",dest="output",type=Path,required=True)
    p.add_argument("--case",choices=["small","official"],required=True)
    o=p.parse_args()
    assert sha(o.jar)==o.expected_jar_sha256
    o.output.mkdir(parents=True,exist_ok=False)
    if o.case=="small":
        report=small(o)
    else:
        args=["--samples",o.inputs/"samples.tsv","--script",o.source/"HPRep.R","--tune-first","mESC_sample1.10k",
              "--tune-second","mouse_brain_sample1.10k","--chromosomes",19,"--resolution",10000,
              "--range",1000000,"--seed",12345]
        dst=run(o.jar,"original",args,o.output/"official")
        report=score_check(dst,o.inputs/"example/direct.results.txt",o.inputs/"example/example.results.txt")
    report["jar_sha256"]=o.expected_jar_sha256
    (o.output/"report.json").write_text(json.dumps(report,indent=2)+"\n")
