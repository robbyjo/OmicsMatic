"""Deterministic synthetic autosomal panel and association table for the MegaPRS integration check."""
import argparse
import hashlib
import json
import os
import random
import subprocess
import sys
from pathlib import Path

def create(folder, n=512, m=1000):
    rng=random.Random(94118)
    with (folder/'panel.fam').open('w') as fam, (folder/'panel.bim').open('w') as bim, \
         (folder/'panel.bed').open('wb') as bed, (folder/'summary.tsv').open('w') as summary:
        for j in range(n):
            print('f'+str(j),'i'+str(j),0,0,0,-9,file=fam)
        bed.write(bytes([108,27,1]))
        summary.write('Predictor\tA1\tA2\tn\tZ\n')
        for k in range(m):
            id_='rs'+str(k+1001)
            a,b=('A','C') if k%2 else ('T','C')
            print(1,id_,0,10000*(k+1),a,b,file=bim)
            if k%4==0:
                maf=rng.uniform(.08,.48)
                anchor=[int(rng.random()<maf)+int(rng.random()<maf) for j in range(n)]
                z=rng.gauss(0,1.5)
            calls=[x if rng.random()<.64 else int(rng.random()<maf)+int(rng.random()<maf) for x in anchor]
            for j in range(0,n,4):
                bed.write(bytes([sum((3,2,0)[g]<<(2*i) for i,g in enumerate(calls[j:j+4]))]))
            effect=rng.gauss(z,1)
            if k%7==0:
                a,b,effect=b,a,-effect
            summary.write(f"{id_}\t{a}\t{b}\t10000\t{effect:.10f}\n")


LDAK_SHA256 = "c40268ad5e24d4de6ba64876e22411181f894e45637aad2f7ed89babcef7cbec"


def digest(file):
    with file.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(jar, binary, folder):
    # Never execute an unverified download. Only the caller-supplied OmicsMatic jar and
    # this exact LDAK build are used. All PLINK data and summaries here are synthetic.
    require(digest(binary) == LDAK_SHA256, "wrong LDAK SHA-256")
    folder.mkdir(mode=0o700)
    create(folder)
    inputs = {f.name: digest(f) for f in sorted(folder.iterdir())}
    cli = ["java", "-jar", str(jar), "megaprs", "fit", "--no-config", "--no-log"]
    common = ["--bfile", "panel", "--her", "0.2"]
    summary = ["--summary", "summary.tsv"]
    runtime = ["--binary", str(binary)]

    def execute(command, expected=0):
        p = subprocess.run(command, cwd=folder, text=True, capture_output=True, timeout=240)
        require(p.returncode == expected,
                f"Expected exit {expected}, got {p.returncode}. {p.stdout[-500:]} {p.stderr[-700:]}")
        return p

    def wrapped(name, model, extra, code=0):
        p = execute(cli + common + ["--out", name, "--model", model] + extra, code)
        dst = folder/name
        status = json.loads((dst/"analysis-status.json").read_text())
        require(status["exit_code"] == code, "wrong status")
        marker = {0: "WARNING", 2: "FAIL2", 3: "SKIP3"}[code]
        require(marker in p.stderr and marker in (dst/"WARNINGS.md").read_text(), "missing diagnostic")
        require(not (dst/"work").exists(), "intermediate files leaked")
        if code:
            require(set(f.name for f in dst.iterdir()) == {"analysis-status.json","manifest.yaml","WARNINGS.md"},
                    "partial products on failure")
        return dst

    ldak_defaults = ["--max-threads", "1", "--random-seed", "42"]
    execute([str(binary), "--calc-cors", "direct", "--bfile", "panel",
             "--window-kb", "500"] + ldak_defaults)
    reports = {}
    for model, count in (("mega", 45), ("bayesr", 35)):
        # Give upstream the original, mixed-orientation Z statistics. The wrapper
        # independently reconciles effect alleles against BIM before fitting.
        execute([str(binary), "--mega-prs", model, *summary, "--cors", "direct",
                 "--model", model, "--skip-cv", "YES", *ldak_defaults,
                 "--summary-imputation", "NO", "--her", "0.2"])
        result = wrapped("wrapped-" + model, model, summary + runtime)
        for raw, actual, width in [("full.effects","results.tsv",count+4),
                                   ("full.probs","probabilities.tsv",count+1)]:
            rows = (folder/(model+"."+raw)).read_text().splitlines()
            require(len(rows)==1001 and all(len(r.split())==width for r in rows), "wrong direct dimensions")
            normalized = "".join("\t".join(r.split())+"\n" for r in rows)
            require(normalized == (result/actual).read_text(), "direct vs wrapped " + actual)
        for raw, actual in [("parameters","parameters.tsv"),("arch","architecture.txt")]:
            require(digest(folder/(model+"."+raw)) == digest(result/actual), "direct vs wrapped " + actual)
        require("reversed_alleles: 143" in (result/"manifest.yaml").read_text(), "allele orientation count")
        reports[model] = {
            "comparisons_per_matrix": count*1000, "absolute_difference": 0,
            "architecture": (result/"architecture.txt").read_text().splitlines(),
            "sha256": {f: digest(result/f) for f in ["results.tsv","probabilities.tsv","parameters.tsv"]},
        }

    # Independent orientation check. Negating every association should negate every
    # weight but leave posterior probabilities and architecture unchanged.
    entries = (folder/"summary.tsv").read_text().splitlines()
    with (folder/"neg.tsv").open("w") as neg:
        print(entries[0],file=neg)
        for line in entries[1:]:
            parts = line.split("\t")
            parts[4] = str(-float(parts[4]))
            print(*parts,sep="\t",file=neg)
    inverse = wrapped("negated","mega",["--summary","neg.tsv"] + runtime)
    original = folder/"wrapped-mega"
    for f in ["architecture.txt","probabilities.tsv","parameters.tsv"]:
        require(digest(inverse/f)==digest(original/f), "unexpected change under sign reversal in " + f)
    a = (original/"results.tsv").read_text().splitlines()
    b = (inverse/"results.tsv").read_text().splitlines()
    require(len(a)==len(b) and a[0]==b[0], "negated matrix changed shape")
    nonzero = 0
    for first,second in zip(a[1:],b[1:]):
        x,y = first.split(),second.split()
        require(x[:4]==y[:4] and len(x)==len(y), "negated matrix changed SNP metadata")
        for u,v in zip(x[4:],y[4:]):
            require(float(u)==-float(v), "sign reversal failed")
            nonzero += int(float(u)!=0)
    require(nonzero>0, "trivial all-zero fit")

    wrapped("missing", "mega", summary, 3)
    (folder/"bad.tsv").write_text((folder/"summary.tsv").read_text().replace("rs1001\tC\tT","rs1001\tG\tT",1))
    wrapped("mismatch","mega",["--summary","bad.tsv"]+runtime,2)
    (folder/"wrong").write_text("not an executable\n")
    wrapped("wrong-runtime","mega",summary+["--binary","wrong"],2)
    require(inputs == {f:digest(folder/f) for f in inputs}, "original fixtures changed")
    return {
        "source": "R037 synthetic verification only", "samples": 512, "snps": 1000,
        "reverse_coded": 143, "model_grids": reports, "negated_nonzero_effects": nonzero,
        "missing_runtime": 3, "allele_mismatch": 2, "wrong_runtime": 2,
        "jar_sha256": digest(jar), "binary_sha256": digest(binary), "input_sha256": inputs,
        "script_sha256": digest(Path(__file__)), "python": sys.version.split()[0],
        "jvm": execute(["java","-version"]).stderr.splitlines()[0],
    }


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "binary", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(verify(args.jar.resolve(),args.binary.resolve(),args.out.resolve()),indent=2))
