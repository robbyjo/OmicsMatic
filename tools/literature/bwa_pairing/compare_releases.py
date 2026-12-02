"""Exercise the packaged read-align command and compare SAM records to direct BWA runs."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess


def check(c, expected=0):
    p = subprocess.run([str(a) for a in c], capture_output=True, timeout=120)
    if p.returncode != expected:
        raise RuntimeError(f"{c[:4]} returned {p.returncode}, expected {expected}: "+(p.stdout+p.stderr).decode(errors="replace")[-1500:])
    return p.stdout


def controls(path):
    r = random.Random(187)
    seq = ["".join(r.choices("ACGT", k=18000)) for _ in range(2)]
    (path/"ref.fa").write_text("".join(f">ref{i}\n{s}\n" for i,s in enumerate(seq)))
    fwd, rev = [], []
    for i, size in enumerate([200,250,600,850,851,1400]):
        start = 1000 + i * 1800
        fwd.append(seq[0][start:start+100])
        rev.append(seq[0][start+size-100:start+size])
    fwd.append(seq[0][14000:14075]+seq[1][9050:9115])
    rev.append(seq[0][14140:14240])
    for mate, reads in [(1,fwd),(2,rev)]:
        with (path/f"r{mate}.fq").open("w") as stream:
            for i,s in enumerate(reads):
                if mate==2:
                    s=s.translate(str.maketrans("ACGT","TGCA"))[::-1]
                stream.write(f"@pair{i}/{mate}\n{s}\n+\n"+("I"*len(s))+"\n")


def content(data):
    lines=data.decode().splitlines()
    # @PG CL records invocations and paths and is compared through the explicit options instead.
    return [line for line in lines if not line.startswith("@PG\t")]


def run(jar,root,output):
    output.mkdir()
    controls(output)
    ref=output/"ref.fa"
    first,second=[output/f"r{i}.fq" for i in (1,2)]
    java=["java","-jar",jar,"read-align"]
    versions=("0.7.17-r1188","0.7.19-r1273")
    results={}
    for edition in versions:
        home=root/edition
        binary=home/"bwa"
        rt=["--bwa",binary,"--bwa-version",edition]
        idx=output/("idx-"+edition)
        check(java+["--method","bwa-index",*rt,"--reference",ref,"--out",idx])
        assert json.loads((idx/"aligner-index.json").read_bytes())["version"]==edition
        prefix=output/("direct-"+edition)
        check([binary,"index","-p",prefix,ref])
        for ext in ("amb","ann","bwt","sa","pac"):
            assert (idx/("reference."+ext)).read_bytes()==Path(str(prefix)+"."+ext).read_bytes()
        cases={}
        for name, insert, mark in [("inferred",None,False),("p187","250,150",True),("p187-no-M","250,150",False),
                                      ("mean","250",False),("explicit-max","250,150,400",False),("explicit-limits","250,150,850,210",False)]:
            dest=output/(edition+"-"+name)
            opts=["--mark-shorter-split-secondary","true"] if mark else []
            if insert:
                opts+=["--insert-size",insert]
            check(java+["--method","bwa-mem",*rt,"--index",idx,"--sample","S1","--reads",first,"--reads2",second,*opts,"--out",dest])
            direct=[binary,"mem","-t","1","-k","19","-T","30","-R",r"@RG\tID:JL1\tSM:S1\tPL:ILLUMINA"]
            if mark:direct+=["-M"]
            if insert:direct+=["-I",insert]
            expected=content(check(direct+[prefix,first,second]))
            actual=content((dest/"alignment.sam").read_bytes())
            assert expected==actual, (edition,name)
            rows=[l.split("\t") for l in actual if not l.startswith("@")]
            cases[name]=dict(sam_records=len(rows),all_records_and_tags_agree=True,
                              proper_names=sorted({r[0] for r in rows if int(r[1]) & 2}),
                              secondary=sum(bool(int(r[1]) & 256) for r in rows),
                              supplementary=sum(bool(int(r[1]) & 2048) for r in rows),
                              stdout_records_sha256=hashlib.sha256(("\n".join(actual)+"\n").encode()).hexdigest())
        assert not cases["inferred"]["proper_names"]
        assert {"pair0","pair1","pair2"}.issubset(cases["p187"]["proper_names"]) and "pair5" not in cases["p187"]["proper_names"]
        assert "pair0" not in cases["explicit-limits"]["proper_names"] and "pair2" not in cases["explicit-max"]["proper_names"]
        assert cases["p187"]["secondary"] and cases["p187-no-M"]["supplementary"]
        # Backtrack remains available with the selected edition, for single and paired reads.
        for mate,reads in [(1,first),(2,second)]:
            (output/(edition+f"-{mate}.sai")).write_bytes(check([binary,"aln","-t","1","-l","32",prefix,reads]))
        for paired in (False,True):
            name="backtrack-"+("pair" if paired else "single")
            dest=output/(edition+"-"+name)
            readopt=["--reads2",second] if paired else []
            check(java+["--method","bwa-backtrack",*rt,"--index",idx,"--reads",first,*readopt,"--sample","S1","--out",dest])
            direct=[binary,"sampe" if paired else "samse","-r",r"@RG\tID:JL1\tSM:S1\tPL:ILLUMINA",prefix,output/(edition+"-1.sai")]
            if paired:direct += [output/(edition+"-2.sai")]
            direct += [first,second] if paired else [first]
            rows=content(check(direct))
            assert content((dest/"alignment.sam").read_bytes())==rows
            cases[name]=dict(all_records_and_tags_agree=True,sam_records=sum(not l.startswith("@") for l in rows))
        results[edition]=dict(build=json.loads((home/"build.json").read_bytes()),index_components_exact=5,cases=cases)
    wrong=output/"wrong-edition"
    check(java+["--method","bwa-index","--bwa",root/versions[0]/"bwa","--reference",ref,"--out",wrong],3)
    assert "0.7.19-r1273" in (wrong/"WARNINGS.md").read_text() and not (wrong/"results.tsv").exists()
    mixed=output/"mixed-index"
    check(java+["--method","bwa-mem","--bwa",root/versions[1]/"bwa","--index",output/("idx-"+versions[0]),"--reads",first,"--sample","S1","--out",mixed],2)
    assert "Index engine/version/schema" in (mixed/"WARNINGS.md").read_text() and not (mixed/"results.tsv").exists()
    return dict(releases=results,wrong_runtime_exit=3,mixed_index_exit=2,jar_sha256=hashlib.file_digest(jar.open("rb"),"sha256").hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","root","output"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args()
    print(json.dumps(run(a.jar.resolve(),a.root.resolve(),a.output.resolve())))
