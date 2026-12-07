"""Repeat eleven composition-only tests on the ten generation-verified soil assemblies."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

from study_prepare import prepare


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("references","previous","work","runtime","jar","receipt"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--existing-direct",type=Path,help="Use a completed original run with one subdirectory for each source accession and the pooled run.")
    p.add_argument("--prepared",type=Path,help="Use the existing checksum-validated Danish FASTA panel and truth table.")
    a=p.parse_args()
    refs,prior,work,runtime,jar,out=(p.resolve() for p in (a.references,a.previous,a.work,a.runtime,a.jar,a.receipt))
    work.mkdir(parents=True,exist_ok=False)
    soil=a.prepared.resolve() if a.prepared else work/"soil"
    if not a.prepared:
        prepare(refs,prior,soil)
    else:
        assert sha256(prior.read_bytes()).hexdigest()=="c57f02753e57c298212613a2ddaedb3c658957d51597db148ad40229d4b4b8a5"
        sources=[r for r in json.loads(prior.read_bytes())["objects"] if r.get("accession")]
        assert len(sources)==10 and {p.stem for p in soil.glob("*.fa")}=={"pooled",*(r["accession"] for r in sources)}
        pool_hash=sha256()
        for r in sources:
            raw=(refs/r["name"]).read_bytes()
            assert r["scope"]=="Danish environmental soil Nitrosotalea genome" and sha256(raw).hexdigest()==r["sha256"]
            original=gzip.decompress(raw)
            assert (soil/(r["accession"]+".fa")).read_bytes()==original
            pool_hash.update(original)
        assert sha256((soil/"pooled.fa").read_bytes()).hexdigest()==pool_hash.hexdigest()
    direct=a.existing_direct.resolve() if a.existing_direct else work/"direct"
    wrapped=work/"packaged"
    for assembly in sorted(soil.glob("*.fa")):
        n=assembly.stem
        if not a.existing_direct:
            loc=direct/n/"bins";loc.mkdir(parents=True)
            subprocess.run([runtime/"bin/metabat2","-i",assembly,"-o",loc/"bin","-m","1500","-s","100000",
                            "-t","1","--seed","31","--saveCls","--unbinned"],check=True)
        else:
            assert (direct/n/"bins/bin").is_file()
        wrapped.mkdir(exist_ok=True)
        subprocess.run(["java","-jar",jar,"metabat2","bin-original","--assembly",assembly,"--min-contig","1500",
            "--min-bin-size","100000","--threads","1","--seed","31","--unbinned","true","--runtime-dir",runtime,
            "--out",wrapped/n],check=True)
    subprocess.run([sys.executable,Path(__file__).with_name("study_comparison.py"),"--soil",soil,"--refs",refs,
                    "--direct",direct,"--packaged",wrapped,"--jar",jar,"--out",out],check=True)


if __name__=="__main__":main()
