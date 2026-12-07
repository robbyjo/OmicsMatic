"""Compare original ADMIXTOOLS 2 on authentic, systematically subsampled genotype input."""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path


def digest(path):
    with Path(path).open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def prepare(root, src):
    inputs = root / "input"
    inputs.mkdir(parents=True, exist_ok=True)
    fam = src.with_suffix(".fam")
    n = len(fam.read_bytes().splitlines())
    step = (n + 3) // 4
    shutil.copyfile(fam, inputs / "panel.fam")
    kept = 0
    with src.with_suffix(".bed").open("rb") as bd, src.with_suffix(".bim").open("rb") as ids, (inputs/"panel.bed").open("wb") as ob, (inputs/"panel.bim").open("wb") as oi:
        magic = bd.read(3)
        assert magic == bytes.fromhex("6c1b01")
        ob.write(magic)
        for i, row in enumerate(ids, 1):
            data = bd.read(step)
            assert len(data) == step
            if (i - 1) % 37 == 0:
                ob.write(data)
                oi.write(row)
                kept += 1
        assert not bd.read(1)
    sets = {"populations": ["Shimao_4k", "preShimao_5k", "YR_MN", "Mbuti", "sEastAsia_EN", "Tianyuan", "Ust-Ishim"],
            "left": ["preShimao_5k", "YR_MN"], "right": ["Mbuti", "sEastAsia_EN", "Tianyuan", "Ust-Ishim"]}
    sets["full-left"] = sets["populations"][:3]
    for name, populations in sets.items():
        (inputs / (name + ".txt")).write_text("\n".join(populations) + "\n")
    (root/"panel.json").write_text(json.dumps({"source_markers": i, "retained_markers": kept, "individuals": n, "interval": 37, "selected_populations": len(sets["populations"])}))


def verify(root, jar, rscript, fixture, label, receipt, reread=False):
    dest = root / label
    dest.mkdir(exist_ok=reread)
    p = root / "input"
    flags = ["--geno-prefix", p/"panel"]
    lists = ["--left",p/"left.txt","--right",p/"right.txt","--target","Shimao_4k"]
    wave = ["--left",p/"full-left.txt","--right",p/"right.txt"]
    blocks = ["--f2-rds",fixture/"blocks.rds"]
    controls, errors = {}, {}
    def run(name, op, opts, expected=0):
        out = dest / name
        args = ["java","-jar",jar,"admixtools2",op,*opts,"--rscript",rscript,"--out",out]
        result = None if reread else subprocess.run(list(map(str,args)),capture_output=True,text=True)
        status = json.loads((out/"analysis-status.json").read_text()) if (out/"analysis-status.json").exists() else {}
        if reread:
            assert status["exit_code"] == expected
        elif result.returncode != expected:
            raise RuntimeError((name, result.returncode, result.stdout[-1500:], result.stderr[-1500:], status))
        products = sorted(f.name for f in out.iterdir() if f.suffix in [".tsv",".rds"]) if out.exists() else []
        warn = []
        if (out/"WARNINGS.md").is_file():
            warn = [s.replace(str(root), "<validation>").replace(str(fixture), "<original-fixture>") for s in (out/"WARNINGS.md").read_text().splitlines()[1:] if s.strip()]
        if expected:
            assert any(("SKIP3" if expected == 3 else "FAIL2") in w for w in warn)
            assert not products, (name, products)
            errors[name] = dict(exit=expected, scientific_products=len(products), warnings=warn)
        else:
            assert products
            controls[name] = dict(exit=0, products=products, warnings=warn)
        return out
    run("f2","f2-original",flags+["--populations",p/"populations.txt","--maxmiss","0.2"])
    for kind, op, opts in [("qpAdm","qpadm-original",lists+["--return-f4","true"]),("qpWave","qpwave-original",wave)]:
        for mode, val in [("shared","false"),("allsnps","true")]:
            run(kind+"-"+mode, op, flags+opts+["--allsnps",val,"--seed","123"])
    run("directory","qpadm-original",["--f2-dir",root/"precomp",*lists,"--seed","123"])
    numbers = json.loads(subprocess.check_output([str(rscript),"--vanilla",str(Path(__file__).with_name("adapter_checks.R")),str(root),label],text=True))
    for name, rule, code in [("open-bound","Mbuti.DG\tNA\t99\nChimp.REF\t0\tNA",0),("unknown-leaf","Missing\tNA\t0",2),("inverted-bound","Mbuti.DG\t3\t2",2)]:
        constraint = dest / (name+".tsv")
        constraint.write_text("pop\tmin\tmax\n"+rule+"\n")
        run(name,"find-graphs-original",blocks+["--numadmix","1","--numgraphs","2","--seed","42","--stop-gen","1","--admix-constraints",constraint],code)
    file = dest/"fixed-tree.tsv"
    file.write_text("from\tto\nR\tMbuti.DG\nR\tN1\nN1\tDenisova.DG\nN1\tN2\nN2\tVindija.DG\nN2\tAltai_Neanderthal.DG\n")
    c = run("identical-graphs","compare-graphs-original",blocks+["--graph",file,"--graph2",file,"--seed","42","--nboot","4","--numstart","1"])
    summary = json.loads((c/"original-result.json").read_text())
    controls["identical-graphs"]["original_result"] = {k:v for k,v in summary.items() if k in ["warnings","metrics"]}
    invalid = dest / "invalid.rds"
    invalid.write_bytes(b"invalid R serialization")
    run("invalid-rds","qpadm-original",["--f2-rds",invalid,*lists],2)
    run("quartet-sites-from-blocks","qpadm-original",blocks+lists+["--allsnps","true"],2)
    run("missing-graph","qpgraph-original",blocks+["--graph",dest/"absent.graph"],3)
    run("missing-f2","qpadm-original",["--f2-rds",dest/"absent.rds",*lists],3)
    orig = rscript
    rscript = dest / "absent-Rscript"
    run("missing-runtime","qpgraph-original",blocks+["--graph",file],3)
    rscript = orig
    data = {"status":"PASS","producer_sha256":digest(jar),"package":"admixtools 2.0.0","source_commit":"b9be65b5e62144c94467ac7868b754a6a00b0e68",
            "systematic_marker_control":json.loads((root/"panel.json").read_text()),"genuine_controls":controls,"numeric_comparisons":numbers,"diagnostics":errors}
    receipt.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["prepare","source","verify","reread"])
    for key in ["root","geno-prefix","jar","rscript","fixture","receipt"]:
        parser.add_argument("--"+key,type=Path,required=(key=="root"))
    parser.add_argument("--label",default="final")
    args = parser.parse_args()
    if args.mode == "prepare":
        prepare(args.root,args.geno_prefix)
    elif args.mode == "source":
        subprocess.run([str(args.rscript),"--vanilla",str(Path(__file__).with_name("adapter_checks.R")),str(args.root),"source"],check=True)
    else:
        verify(args.root,args.jar,args.rscript,args.fixture,args.label,args.receipt,args.mode=="reread")
