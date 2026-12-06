"""Exercise source error handling and packaged diagnostics without publishing individual calls."""
import hashlib
import json
import resource
import subprocess
import sys
from pathlib import Path


def qualification(jar, prefix, root, receipt):
    root.mkdir(parents=True, exist_ok=False)
    sites = root/"sites.snpAD"
    sites.write_text("21\t101\tA\tA:+:0\tT:-:0\n21\t102\tC\tC:+:0\tC:-:0\n")
    errors = root/"errors.txt"
    errors.write_text("".join(f"0\t{a}\t{b}\t{float(a==b)}\n" for a in "ACGT" for b in "ACGT"))
    impossible = root/"impossible.txt"
    impossible.write_text("".join(f"0\t{a}\t{b}\t0\n" for a in "ACGT" for b in "ACGT"))
    prior = root/"prior.txt"
    prior.write_text(",".join(["0.1"]*10)+"\n")
    zero = root/"zero.txt"
    zero.write_text("0,"+",".join(["0.1"]*9)+"\n")
    bad = root/"bad.snpAD"
    bad.write_text("22\t101\tA\tA:+:0\n")
    report = {}
    def run(label, args):
        cwd=root/label
        cwd.mkdir()
        with (cwd/"stdout").open("wb") as out,(cwd/"stderr").open("wb") as err:
            result = subprocess.run(list(map(str,args)),cwd=cwd,stdout=out,stderr=err)
        return result.returncode, (cwd/"stdout").read_text(), (cwd/"stderr").read_text()
    def wrapped(label, op, args, status, words, runtime=prefix):
        outdir=root/(label+"-outputs")
        code, _, err = run(label, ["java","-jar",jar,"snpad",op,"--runtime-dir",runtime,
                                  "--source",prefix/"source","--out",outdir,*args])
        warn=(outdir/"WARNINGS.md").read_text()
        if code != status or not all(w.lower() in warn.lower() or w.lower() in err.lower()
                                     or ((outdir/"runtime-error.txt").is_file() and
                                         w.lower() in (outdir/"runtime-error.txt").read_text().lower()) for w in words):
            raise ValueError(f"Unexpected {label} result. Read the private diagnostic.")
        present=[n for n in ("sites.snpAD","priors.txt","errors.txt","calls.vcf") if (outdir/n).is_file()]
        if code and present:
            raise ValueError("A failed original run published partial scientific output")
        return {"exit":code,"prominent_warning":True,"scientific_outputs":present}
    b=prefix/"bin"
    direct, _, err=run("zero-prior-direct",[b/"snpADCall","-e",errors,"-p",zero,sites])
    if direct == 0 or "is zero" not in err:
        raise ValueError("Expected explicit upstream zero-prior failure")
    report["zero_prior"]={"direct_exit":direct,**wrapped("zero-prior","call-original",
                         ["--input",sites,"--errors",errors,"--priors",zero],2,["exit"])}
    direct, raw, _=run("impossible-direct",[b/"snpADCall","-e",impossible,"-p",prior,sites])
    if direct != 0 or "9223372036854775808" not in raw:
        raise ValueError("Expected original Linux all-impossible posterior sentinel")
    report["impossible_model"]={"direct_exit":direct,"unsigned_sentinel_observed":True,
        **wrapped("impossible","call-original",["--input",sites,"--errors",impossible,"--priors",prior],2,["posterior"])}
    manifest=root/"input.tsv"
    manifest.write_text("input\nsites.snpAD\nbad.snpAD\n")
    direct, raw,_=run("cross-chrom-direct",[b/"snpADjoin",sites,bad])
    if direct or raw.count("\n") != 2:
        raise ValueError("Expected two upstream output rows from three cross-chromosome input rows")
    report["cross_chromosome_join"]={"direct_exit":direct,"original_output_rows":2,"true_coordinate_union":3,
         **wrapped("cross-chrom","join-original",["--inputs",manifest],2,["chromosome"])}
    report["missing_runtime"]=wrapped("missing","call-original",["--input",sites,"--errors",errors,"--priors",prior],
                                      3,["runtime"],root/"absent")
    # A small genuine-data empirical fit is tested elsewhere. This direct call alone
    # verifies v0.3.11's invalid fitted-error output request under single-pass mode.
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    direct,_,_=run("norepeat-errors-direct",[b/"snpAD","-c","1","-R","-O",root/"unexpected-errors.txt",
                                            "-o",root/"temporary-priors.txt",sites])
    report["single_pass_with_errors"]={"direct_exit":direct,"valid_fitted_errors":False,
                                      "packaged_choice":"priors-only with a warning; exercised on genuine input"}
    if direct == 0 and (root/"unexpected-errors.txt").stat().st_size:
        raise ValueError("Review original single-pass error result before publishing")
    meta={"status":"PASS","jar_sha256":hashlib.file_digest(jar.open("rb"),"sha256").hexdigest(),
          "cases":report}
    receipt.write_text(json.dumps(meta,indent=2)+"\n")


if __name__ == "__main__":
    qualification(*(Path(p).resolve() for p in sys.argv[1:]))
