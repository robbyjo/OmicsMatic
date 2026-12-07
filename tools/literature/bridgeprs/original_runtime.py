"""Measure the inputs and private runtimes used for both genuine BridgePRS releases."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
from original_install import ARCHIVES, COMMIT, PAPER, PAPER_SHA, sha


def identity(data):
    files = [p for p in data.rglob("*") if p.is_file() and
             (p.relative_to(data).parts[0] in ("bfiles","sumstats") or len(p.relative_to(data).parts)==1)
             and p.suffix != ".config"]
    digest = hashlib.sha256()
    for f in sorted(files):
        digest.update((f.relative_to(data).as_posix()+"\0"+sha(f)+"\n").encode())
    n = lambda p: len(p.read_bytes().splitlines())
    phenotypes = {}
    for name in ("eur_test", "afr_test", "afr_valid"):
        table = (data/(name+".dat")).read_text().splitlines()
        header = table[0].split()
        y = header.index("y.binary")
        phenotypes[name] = {"rows":len(table)-1, "cases":sum(float(r.split()[y]) for r in table[1:])}
    return dict(files=len(files), content_and_name_sha256=digest.hexdigest(), phenotypes=phenotypes,
                chromosomes=sum((data/f"bfiles/chr{c}.bed").is_file() for c in range(1,23)),
                genotype_people=n(data/"bfiles/chr1.fam"),
                genotype_markers=sum(n(data/f"bfiles/chr{c}.bim") for c in range(1,23)),
                qc_rsids=n(data/"sumstats/qc_snplist3.txt"),
                euros_ld=n(data/"eur_ids.txt"), afr_ld=n(data/"afr_ids.txt"),
                summary_rows={p:sum(sum(1 for _ in gzip.open(data/f"sumstats/{p}.chr{c}.glm.linear.gz","rb"))-1
                                    for c in range(1,23)) for p in ("eur","afr")})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scratch", type=Path, required=True)
    ap.add_argument("--install-root", type=Path, required=True)
    ap.add_argument("--restored-paper", type=Path, required=True)
    ap.add_argument("--restored-data", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    root = args.scratch
    versions = {}
    for name,rev,archive,example,installed in [
        ("0.1",PAPER_SHA,PAPER,"publication","0.1"),
        ("2023-11-13",COMMIT,f"BridgePRS-{COMMIT}.tar.gz",f"BridgePRS-{COMMIT}","e441bccd")]:
        rt = args.install_root/installed
        src = root/example
        files = ["LICENSE","bridgePRS","src/Bash/BridgePRS.sh"] + sorted(
            p.relative_to(rt).as_posix() for p in (rt/"src/Rscripts").glob("*.R"))
        original_hashes = {n:sha(src/n) for n in files}
        assert all(sha(rt/n)==value for n,value in original_hashes.items())
        env = dict(os.environ, R_LIBS_USER=str(rt/"Rlib"))
        expr = """for(p in c("BEDMatrix","crochet","data.table","doMC","MASS","boot","optparse","glmnet","parallel")) {
                      stopifnot(requireNamespace(p, quietly=TRUE)); cat(p,as.character(packageVersion(p)),sep="\\t");cat("\\n")
                  }"""
        pkg = subprocess.check_output(["Rscript","--vanilla","-e",expr],env=env,text=True)
        versions[name] = dict(source_commit=rev,source_archive=archive,source_archive_sha256=ARCHIVES[archive][0],
                              private_runtime=str(rt),source_hashes=original_hashes,example=identity(src/"data"),
                              plink_sha256=sha(rt/"bin/plink"),plink=subprocess.check_output([str(rt/"bin/plink"),"--version"],text=True).strip(),
                              r_version=subprocess.check_output(["Rscript","--version"],text=True).strip(),
                              r_packages=dict(r.split("\t") for r in pkg.splitlines()))
    overlap = versions["0.1"]["example"]==versions["2023-11-13"]["example"]
    assert overlap and all(sha(args.restored_paper/n)==v for n,v in versions["0.1"]["source_hashes"].items())
    assert identity(args.restored_data)==versions["0.1"]["example"]
    results = dict(status="PASS", method_paper="10.1038/s41588-023-01583-9", publication="2023-12-20",
                   paper_software_concept_doi="10.5281/zenodo.8385983",paper_software_version_doi="10.5281/zenodo.8385984",
                   releases=versions, shared_complete_example_identity=overlap, fresh_paper_runtime_and_data_restore_verified=True)
    with args.out.open("x") as f:
        json.dump(results,f,indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
