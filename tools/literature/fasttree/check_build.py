"""Verify the FastTree CLI package, compiled classes, JUnit results and its normal error/recovery paths."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from xml.etree.ElementTree import parse
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[3]
MAIN=["org/jlinalg/cli/"+s for s in ("JLinAlgCli","FastTreeCli","FastTreeData","FollowupSupport","RegenieRuntime")]
MAIN.append("org/jlinalg/phylogeny/NewickTree")
TEST=["org.jlinalg.cli.FastTreeCliTest","org.jlinalg.cli.FastTreeDataTest"]


def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for part in iter(lambda:f.read(1048576),b""):h.update(part)
    return h.hexdigest()


def check(args):
    root=args.work.resolve()
    root.mkdir(parents=True,exist_ok=False)
    build=args.build.resolve()
    jar,=(build/"cli").glob("*.jar")
    members={}
    target=build/"classes/java/main"
    with ZipFile(jar) as z:
        for stem in MAIN:
            primary=(target/stem).with_suffix(".class")
            for f in [primary,*sorted(primary.parent.glob(primary.stem+"$*.class"))]:
                key=f.relative_to(target).as_posix()
                assert z.read(key)==f.read_bytes(),key
                members[key]=digest(f)
    passed={}
    for suite in TEST:
        r=parse(build/"test-results/test"/("TEST-"+suite+".xml")).getroot()
        assert all(int(r.attrib[k])==0 for k in ("skipped","errors","failures"))
        assert int(r.attrib["tests"])>0
        passed[suite]=int(r.attrib["tests"])
    controls={}
    def run(label,argv,code,marker):
        result=subprocess.run([args.java,"-jar",str(jar),"fasttree",*argv],capture_output=True,text=True)
        assert result.returncode==code and marker in result.stdout+result.stderr,(label,result)
        controls[label]=dict(exit=code,expected_message=marker)
    dna=root/"alignment.fa"
    dna.write_text(">a\nAACT\n>b\nAGCT\n",encoding="utf8")
    run("help",["--help"],0,"Gamma20")
    run("infer_help",["infer","--help"],0,"--executable")
    run("unknown_subcommand",["align"],2,"Use fasttree infer")
    run("duplicate_option",["infer","--out","first","--out","second"],2,"Duplicate")
    run("missing_output",["infer","--type","protein"],2,"--out")
    for name,flags,code,marker in [
        ("missing_alignment",["--alignment",str(root/"absent.fa")],3,"Supply a readable aligned FASTA"),
        ("missing_original",["--alignment",str(dna),"--executable",str(root/"absent-bin")],3,"--executable"),
        ("type_model_mismatch",["--type","nucleotide","--model","jtt"],2,"does not apply"),
        ("unsupported_edition",["--version","2.0"],2,"Supported releases"),
        ("invalid_seed",["--seed","-1"],2,"seed must be in")]:
        dest=root/name
        run(name,["infer",*flags,"--out",str(dest)],code,marker)
        log=(dest/"WARNINGS.md").read_text(encoding="utf8")
        assert ("SKIP3" if code==3 else "FAIL2") in log and not (dest/"results").exists()
    old=root/"missing_original"
    prior=digest(old/"manifest.yaml")
    run("existing_run",["infer","--alignment",str(dna),"--out",str(old)],2,"Output already exists")
    assert digest(old/"manifest.yaml")==prior
    sources=["src/main/java/"+s+".java" for s in MAIN]+["src/test/java/"+s.replace(".","/")+".java" for s in TEST]
    return dict(jar_sha256=digest(jar),jar_bytes=jar.stat().st_size,passing_tests=passed,failures=0,skipped=0,
                controls=controls,sha256_packaged=members,sha256_sources={s:digest(ROOT/s) for s in sources})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java",default="java")
    p.add_argument("--build",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--report",type=Path,required=True)
    args=p.parse_args()
    report=check(args)
    with args.report.open("x",encoding="utf8",newline="\n") as f:
        json.dump(report,f,indent=2)
        f.write("\n")
