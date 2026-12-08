"""Run the original release, packaged adapter and native Lin-Sullivan analysis on prepared study inputs."""
import argparse, concurrent.futures, hashlib, json, subprocess
from pathlib import Path

def run(root,jar):
    root=root.resolve();jar=jar.resolve()
    expected="8c944c3de4852f8889b208b5c0214064594aa00b795eea68b0c68de7272958be"
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==expected
    src=Path.home()/".local/opt/omicsmatic/re2c/1.06"
    def execute(path):
        out=root/"runs"/path.name;out.mkdir(parents=True,exist_ok=True)
        args=["--input",str(path/"input.txt")];cor=str(path/"cor.txt")
        commands=[
            ("direct",["bash",str(src/"RE2C.bash"),*args,"--output",str(out/"upstream"),"--cor",cor,"--threads","1"]),
            ("native",["java","-jar",str(jar),"re2c","lin-sullivan",*args,"--correlation",cor,"--out",str(out/"native")]),
            ("original",["java","-jar",str(jar),"re2c","original",*args,"--source",str(src),"--threads","1","--correlation",cor,"--out",str(out/"original")])]
        for name,cmd in commands:
            with (out/(name+".log")).open("w") as f:
                proc=subprocess.run(cmd,cwd=out,stdout=f,stderr=subprocess.STDOUT,timeout=900)
            if proc.returncode!=0:raise RuntimeError(f"{path.name}/{name}: exit {proc.returncode}")
        print(path.name,flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as e:
        list(e.map(execute,sorted((root/"prepared").iterdir())))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);a=p.parse_args();run(a.root,a.jar)
