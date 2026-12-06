"""Replay the paper's full multi-platform union independently of the chromosome-scale MAPS refit."""
import argparse
import ast
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess


CODE_SHA = "4886fb3907b32cddeb2e1706ecdc772b8053d9b90a4f31755dc22c22cf257d3a"


def settings(script):
    tree=ast.parse(script)
    triples=[s.value.value for s in tree.body if isinstance(s,ast.Expr) and isinstance(s.value,ast.Constant) and isinstance(s.value.value,str) and "fil_list = [" in s.value.value]
    assert len(triples)==1
    def get(body):
        return {n.targets[0].id:ast.literal_eval(n.value) for n in body if isinstance(n,ast.Assign)
                and isinstance(n.targets[0],ast.Name) and n.targets[0].id in {"fil_list","names","outfil"}}
    return get(tree.body), get(ast.parse(triples[0]).body), triples[0]


def one(sources,work,dest,python,cell):
    code=(sources/"P003-combine.py").read_bytes()
    if sha256(code).hexdigest()!=CODE_SHA:
        raise ValueError("Paper source changed")
    code=code.decode()
    first,second,second_text=settings(code)
    config=first if cell=="H1" else second
    if cell=="HFF":
        # Execute the authors' own alternate HFFc6 parameters, leaving both selection functions and union calculation unchanged.
        token="'''"+second_text+"'''"
        assert code.count(token)==1
        code=code.replace(token,second_text)
    run=work/cell;run.mkdir()
    for n in config["fil_list"]:
        (run/n).symlink_to((sources/n).absolute())
    script=run/"union.py";script.write_text(code)
    with (run/"direct.log").open("xb") as log:
        proc=subprocess.run([python,str(script)],cwd=run,stdout=log,stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError("Original union failed for "+cell)
    result=dest/config["outfil"]
    (run/config["outfil"]).rename(result)
    observed=Counter(result.read_bytes().splitlines())
    with gzip.open(sources/("P003-"+cell+"-released-union.bedpe.gz"),"rb") as fin:
        original=Counter(x.rstrip(b"\r\n") for x in fin)
    def plac(rows):
        return sum(n for r,n in rows.items() if b"H3K4me3-PLACSeq" in r.split(b"\t")[-1].split(b","))
    name=next(x for x in config["fil_list"] if "_PLACSeq.Bing.loops.10kb.bedpe" in x)
    caller=sum(1 for line in (sources/name).open() if line.strip())
    return dict(source_components=len(config["fil_list"]),original_MAPS_10kb_rows=caller,
                published_union_rows=sum(original.values()),regenerated_union_rows=sum(observed.values()),
                author_only_rows=sum((original-observed).values()),regenerated_only_rows=sum((observed-original).values()),
                overlap_rows=sum((original&observed).values()),published_union_with_PLACseq=plac(original),regenerated_union_with_PLACseq=plac(observed),
                published_union_rows_are_coordinate_and_platform_labels=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["sources","work","out","python"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    a.work.mkdir();a.out.mkdir()
    with ThreadPoolExecutor(2) as pool:
        jobs={cell:pool.submit(one,a.sources,a.work,a.out,a.python,cell) for cell in ["H1","HFF"]}
        results={cell:f.result() for cell,f in jobs.items()}
    (a.out/"comparison.json").write_text(json.dumps(results,indent=2)+"\n")
