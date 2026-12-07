"""Replay all public MAGMA.Celltyping release-specific workflows in a newly built Java package."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess


def cases(scratch):
    return {
        "AIBS-1": ("AIBS", 1, scratch / "ctd_AIBS.rds", "human", False),
        "AIBS-1-prepared": ("AIBS", 1, scratch / "direct-AIBS/prepared-ctd.rds", "human", True),
        "Zeisel2015-1": ("Zeisel2015", 1, scratch / "ctd_Zeisel2015.rds", "human", False),
        "Zeisel2015-2": ("Zeisel2015", 2, scratch / "ctd_Zeisel2015.rds", "human", False),
        "canonical-1": ("canonical", 1, scratch / "canonical-source.rds", "mouse", False),
        "canonical-2": ("canonical", 2, scratch / "canonical-source.rds", "mouse", False),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--runtime", required=True, type=Path)
    parser.add_argument("--scratch", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    root, out, rt = (p.resolve() for p in (args.scratch, args.out, args.runtime))
    jar = args.jar.resolve(strict=True)
    out.mkdir(parents=True, exist_ok=False)
    # The author's ExperimentHub object is RDA; this is a lossless RDS serialization for the CLI.
    subprocess.run(["Rscript", "--vanilla", "-e",
        'a<-commandArgs(TRUE);e<-new.env();n<-load(a[1],envir=e);stopifnot(identical(n,"ctd"));'
        'if(!file.exists(a[2])) saveRDS(e$ctd,a[2]);stopifnot(identical(serialize(e$ctd,NULL),serialize(readRDS(a[2]),NULL)))',
        str(root/"ctd-EH5376.rda"), str(root/"canonical-source.rds")], check=True)
    prefix = root/"direct-AIBS/MAGMA_Files/ieu-a-298.tsv.gz.35UP.10DOWN/ieu-a-298.tsv.gz.35UP.10DOWN"
    def run(item):
        name, (_, level, ctd, species, prepared) = item
        cmd = ["java","-jar",str(jar),"magma-celltyping","run","--runtime-dir",str(rt),
            "--genes-raw", str(prefix)+".genes.raw","--genes-out",str(prefix)+".genes.out",
            "--ctd",str(ctd),"--level",str(level),"--mode","both","--ctd-species",species,
            "--prepared-ctd",str(prepared).lower(),"--out",str(out/name),
            "--magma",str(rt/"bin/magma"),"--r-library",str(rt/"Rlib"),"--rscript","/usr/bin/Rscript"]
        with (out/(name+".log")).open("wb") as log:
            subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(run, cases(root).items()))


if __name__ == "__main__":
    main()
