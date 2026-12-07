"""Exercise data and memory admissions of the packaged RareEffect estimator with measured inputs."""
import argparse, hashlib, json, subprocess
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","input","out"):p.add_argument("--"+k,required=True,type=Path)
    a=p.parse_args(); a.out.mkdir()
    g=a.input/"mac3/genotypes.tsv";v=a.input/"mac3/variants.tsv";n=a.input/"null.tsv"
    duplicate=a.out/"duplicate.tsv"; data=g.read_text().splitlines()
    duplicate.write_text("\n".join(data[:2]+[data[1]])+"\n")
    empty=a.out/"nonoverlap.tsv";empty.write_text("sample_id\tresidual\nabsent1\t1\nabsent2\t0\n")
    invalid=a.out/"invalid-null.tsv";invalid.write_text(n.read_text().replace(data[1].split("\t")[0],"",1))
    constant=a.out/"constant.tsv";constant.write_text("\n".join(row.split("\t",1)[0]+("\tresidual" if i==0 else "\t0") for i,row in enumerate(n.read_text().splitlines()))+"\n")
    wide=a.out/"large-row.tsv";wide.write_text(data[0]+"\n"+"x"*180000+"\t1\n")
    controls=[("missing",a.out/"missing.tsv",v,n,3,"SKIP3",[]),
              ("duplicate",duplicate,v,n,2,"duplicate",[]),("nonoverlap",g,v,empty,3,"Fewer than two",[]),
              ("malformed-null",g,v,invalid,2,"Malformed",[]),("constant",g,v,constant,2,"nonconstant",[]),
              ("memory",wide,v,n,2,"sparse upstream runtime",["--max-memory-mib","1"])]
    result=[]
    for name,genotype,variants,null,expected,warning,extra in controls:
        out=a.out/name
        cmd=["java","-jar",str(a.jar),"rareeffect","fit","--genotypes",str(genotype),"--variants",str(variants),
             "--null",str(null),"--trait","quantitative","--out",str(out),*extra]
        run=subprocess.run(cmd,capture_output=True,text=True)
        assert run.returncode==expected and warning in run.stderr,(name,run.returncode,run.stderr)
        assert warning in (out/"WARNINGS.txt").read_text() and (out/"manifest.yaml").is_file()
        assert not any((out/f).exists() for f in ["effects.tsv","heritability.tsv","components.tsv"])
        result.append(dict(case=name,exit_code=run.returncode,diagnostic=warning,no_scientific_result=True))
    cmd=["java","-jar",str(a.jar),"rareeffect","fit","--genotypes",str(g),"--variants",str(v),"--null",str(n),
         "--trait","quantitative","--out",str(a.out/"missing")]
    before=(a.out/"missing/WARNINGS.txt").read_bytes()
    assert subprocess.run(cmd,capture_output=True).returncode==2 and before==(a.out/"missing/WARNINGS.txt").read_bytes()
    result.append(dict(case="existing-destination",exit_code=2,original_bytes_unchanged=True))
    with a.jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    (a.out/"FIT-DIAGNOSTICS.json").write_text(json.dumps(dict(status="PASS",jar_sha256=sha,cases=result),indent=2)+"\n")
    print(len(result),"diagnostics passed")
if __name__=="__main__":main()
