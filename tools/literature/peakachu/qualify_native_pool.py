"""Compare every pooled field to original Peakachu on human data and generated edge cases."""
import argparse
import hashlib
import json
import random
import subprocess
from pathlib import Path


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def calls(path):
    result = []
    with path.open() as stream:
        for line in stream:
            chrom,start,end,other,left,right,prob,signal = line.split()
            result.append((chrom,int(start),int(end),other,int(left),int(right),float(prob),float(signal)))
    return result


def qualify(name, scores, original, resolution, threshold, args):
    dest = args.out/name
    cmd = ["java","-jar",str(args.jar),"peakachu","pool","--scores",str(scores),"--out",str(dest),
           "--resolution",str(resolution),"--threshold",str(threshold)]
    with (args.out/(name+".log")).open("xb") as log:
        subprocess.run(cmd,cwd=args.out,check=True,stdout=log,stderr=subprocess.STDOUT,timeout=300)
    native = dest/"loops.bedpe"
    observed,expected = calls(native),calls(original)
    if observed != expected:
        first = next(((i,a,b) for i,(a,b) in enumerate(zip(observed,expected)) if a!=b),None)
        raise ValueError((name,len(observed),len(expected),"native only",len(set(observed)-set(expected)),
                          "original only",len(set(expected)-set(observed)),"first mismatch",first))
    with scores.open("rb") as stream:
        rows = sum(1 for _ in stream)
    return dict(name=name,resolution=resolution,threshold=threshold,input_score_rows=rows,loop_rows=len(expected),
                same_order_and_all_eight_fields=True,input_sha256=sha(scores),original_sha256=sha(original),
                native_sha256=sha(native))


def edge_input(file):
    rng = random.Random(20261210)
    with file.open("x") as out:
        for trial in range(60):
            chrom = "fixture"+str(trial)
            offset = trial%3
            for x in range(42):
                for gap in range(10,28):
                    if rng.random() > .08 + .08 * (trial%5):
                        continue
                    y = x+gap
                    probability = rng.choice([.5,.8,.9,.95,1.])
                    signal = rng.randrange(1,7)
                    fields = [chrom,x+offset,x+offset+1,chrom,y+offset,y+offset+1,probability,signal]
                    print(*fields,sep="\t",file=out)
                    if rng.random() < .05:
                        fields[-1] = rng.randrange(0,10)
                        print(*fields,sep="\t",file=out)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for n in ("study","gm12878","jar","peakachu","out"):
        parser.add_argument("--"+n,type=lambda s:Path(s).absolute(),required=True)
    args = parser.parse_args()
    args.out.mkdir()
    results = []
    for name in ["H1-HiC","HFF-HiC","H1-MicroC","HFF-MicroC","HFF-PLAC"]:
        folder = args.study/name
        resolution = 5000 if name == "HFF-PLAC" else 10000
        for threshold in (.80,.90,.95):
            results.append(qualify(f"{name}-{threshold:.2f}",folder/"scores.bedpe",
                            folder/f"loops-{threshold:.2f}.bedpe",resolution,threshold,args))
    for weight in ("weight","raw"):
        for threshold in (.85,.90,.95):
            results.append(qualify(f"GM12878-{weight}-{threshold:.2f}",args.gm12878/(weight+".bedpe"),
                            args.gm12878/f"{weight}-{threshold:.2f}.bedpe",10000,threshold,args))
    source = args.out/"edge-cases.bedpe"
    edge_input(source)
    original = args.out/"edge-cases-original.bedpe"
    with (args.out/"edge-original.log").open("xb") as log:
        subprocess.run([str(args.peakachu),"pool","--infile",str(source),"--outfile",str(original),
                        "--resolution","1","--threshold","0.9"],stdout=log,stderr=subprocess.STDOUT,
                       cwd=args.out,check=True,timeout=300)
    edge = qualify("edge-cases",source,original,1,.90,args)
    report = {"status":"PASS","program":"Peakachu 2.3","jar_sha256":sha(args.jar),"human_comparisons":results,
              "human_loop_rows_compared":sum(x["loop_rows"] for x in results),
              "human_comparisons_count":len(results),"edge_case_chromosomes":60,"edge_case_comparison":edge}
    (args.out/"NATIVE-POOL.json").write_text(json.dumps(report,indent=2)+"\n")
    print(len(results),"human runs,",report["human_loop_rows_compared"],"loop rows; edge calls",edge["loop_rows"])


if __name__ == "__main__":
    main()
