"""Exercise the study releases on public protein panels using direct and packaged commands."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

PROFILES={
    "millet-pfam":("5.52-86.0","millet","Pfam",True,False),
    "millet-all":("5.52-86.0","millet",None,True,True),
    "wheat-all":("5.73-104.0","wheat",None,True,True),
    "cucumber-all":("5.59-91.0","cucumber",None,False,False),
    "aliases-pfam":("5.73-104.0","aliases","Pfam",True,False),
}


def run(cmd,log,env):
    with log.open("w") as out:
        return subprocess.run([str(x) for x in cmd],env=env,stdout=out,stderr=subprocess.STDOUT).returncode


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("profile",choices=PROFILES)
    p.add_argument("prefix",type=Path)
    p.add_argument("java11",type=Path)
    p.add_argument("--java",default="java",help="Java 21 or later for the packaged CLI")
    args=p.parse_args()
    v,organism,apps,go,pathways=PROFILES[args.profile]
    home=args.prefix.resolve()/v
    fa=Path(organism+".faa").resolve()
    if args.profile=="aliases-pfam":
        first=Path("millet.faa").read_text().splitlines()[1]
        fa.write_text(f">first\n{first}\n>same_sequence\n{first}\n>short_control\nMA\n")
    dest=Path("run-"+args.profile).resolve()
    dest.mkdir()
    env=dict(os.environ,JAVA_HOME=str(args.java11),PATH=str(args.java11/"bin")+":"+os.environ["PATH"])
    env.pop("INTERPROSCAN_CONF",None)
    if (home/"initial_setup.py").is_file() and not (home/"setup.py").is_file():
        with (dest/"indexing.log").open("w") as log:
            subprocess.run([sys.executable,"initial_setup.py"],cwd=home,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    ip=[home/"interproscan.sh","-i",fa,"-t","p","-f","TSV","-o",dest/"direct.tsv","-T",dest/"temp","-cpu","2","-dp","-iprlookup"]
    wrapper=[args.java,"-jar",Path("omicsmatic-0.4.1.jar").resolve(),"interproscan","--method","scan",
             "--edition",v,"--home",home,"--java-home",args.java11,"--fasta",fa,"--cpu","2",
             "--goterms",str(go).lower(),"--pathways",str(pathways).lower(),"--out",dest/"package"]
    if apps:
        ip+=["-appl",apps]
        wrapper+=["--applications",apps]
    if go:ip+=["-goterms"]
    if pathways:ip+=["-pa"]
    direct=run(ip,dest/"direct.log",env)
    wrapped=run(wrapper,dest/"package.log",os.environ.copy())
    (dest/"exits.json").write_text(json.dumps({"direct":direct,"packaged":wrapped})+"\n")
    if direct or wrapped:raise SystemExit(f"{args.profile}: direct {direct}, packaged {wrapped}. Inspect {dest}")
    subprocess.run([sys.executable,"interproscan_compare.py","--direct",dest/"direct.tsv","--package",dest/"package",
                    "--out",dest/"comparison.json"],check=True)


if __name__=="__main__":
    main()
