"""Extract the specific publisher tables and numerical plots used by the BRCA verification.

The input archives must be the published, byte-verified results. Use a new private output directory.
"""
import argparse
from pathlib import Path
import shutil
import tarfile

from original_references import SOURCES, LOWPASS_AUX, digest


CORE = {"all_lesions.conf_99.txt", "amp_genes.conf_99.txt", "del_genes.conf_99.txt", "scores.gistic",
        "broad_significance_results.txt", "amp_qplot.fig", "del_qplot.fig"}
AUX = {"Gistic2_Analysis_22507321_D.cap1.5.mat", "Gistic2_Analysis_22507321_orig_stats.mat"}
LOW_AUX = {"Gistic2_Analysis_22507698_D.cap2.mat"}


def extract(archive, dest, selection, lock):
    with archive.open("rb") as f:
        if digest(f)!=lock[2] or archive.stat().st_size!=lock[1]:
            raise ValueError("Archive differs from the public release: "+archive.name)
    dest.mkdir()
    seen = set()
    with tarfile.open(archive,"r:gz") as src:
        for member in src:
            n = Path(member.name).name
            if n in selection:
                if n in seen or not member.isfile() or member.issym():
                    raise ValueError("Unexpected original tar member: "+n)
                with (dest/n).open("xb") as out, src.extractfile(member) as f:
                    shutil.copyfileobj(f,out,2<<20)
                seen.add(n)
    if seen!=selection:
        raise ValueError("Incomplete source archive: "+str(selection-seen))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    a.out.mkdir(mode=0o700)
    for name,sub,selection in [("results.tar.gz","snp6",CORE),("low-results.tar.gz","lowpass",CORE),
                                  ("aux-inputs.tar.gz","snp6-aux",AUX),("low-aux.tar.gz","lowpass-aux",LOW_AUX)]:
        extract(a.refs/name,a.out/sub,selection,{**SOURCES,**LOWPASS_AUX}[name])


if __name__=="__main__":
    main()
