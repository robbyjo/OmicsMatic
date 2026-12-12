"""Generate an independent numerical input and invoke original HPRep stages 2 and 3."""
import argparse
import csv
import math
from pathlib import Path
import random
import subprocess


def poisson(rng, mean):
    bound = math.exp(-mean)
    product = 1.
    count = 0
    while product > bound:
        product *= rng.random()
        count += 1
    return count - 1


def prepare(root):
    raw = root / "raw"
    raw.mkdir(parents=True)
    data = root / "samples"
    data.mkdir()
    bins = 100
    anchor = {i for i in range(bins) if i % 3 != 1}
    for idx, name in enumerate(["A", "B", "C"]):
        rng = random.Random(139 + idx)
        with (raw / ("reg_raw.chr1." + name + ".and")).open("w") as and_file, (raw / ("reg_raw.chr1." + name + ".xor")).open("w") as xor_file:
            writers = [csv.writer(f, delimiter="\t", lineterminator="\n") for f in [xor_file, and_file]]
            for writer in writers:
                writer.writerow(["bin1_mid","bin2_mid","dist","count","logl","loggc","logm","logShortCount"])
            for left in range(bins):
                for right in range(left+1, min(bins, left+14)):
                    if left not in anchor and right not in anchor:
                        continue
                    genomic = random.Random(109 * left + 31 * right)
                    cov = [genomic.uniform(.1,1.8) for _ in range(4)]
                    pattern = ((left + (3 if idx == 2 else 0) * right) % 13) / 10.
                    mean = math.exp(.2 + .5*cov[0] - .2*cov[1] + .2*cov[2] + .4*cov[3] + pattern)
                    observed = poisson(rng, rng.gammavariate(8.,mean/8.))
                    writers[int(left in anchor and right in anchor)].writerow([left*5000,right*5000,right-left,observed,*cov])
        with (data/(name+".anchors.txt")).open("w") as out:
            out.write("chr\tstart\tend\n")
            for b in sorted(anchor):
                out.write(f"chr1\t{5000*b}\t{5000*(b+1)}\n")
    with (root/"samples.tsv").open("w") as out:
        out.write("sample\tnormalized\tanchors\n")
        for name in "ABC":
            out.write(f"{name}\tsamples/{name}.normalized.txt\tsamples/{name}.anchors.txt\n")


def execute(args, log):
    with log.open("x") as f:
        subprocess.run([str(s) for s in args], stdout=f, stderr=subprocess.STDOUT, check=True)


def direct(root, source, rscript):
    raw = str(root/"raw") + "/"
    data = str(root/"samples") + "/"
    for name in "ABC":
        execute([rscript,"--vanilla",source/"normalize_bins.R",raw,"reg_raw",name,5000,1,"None","pospoisson",data],
                root/(name+"-pospoisson.log"))
    nb=root/"nb"
    nb.mkdir()
    execute([rscript,"--vanilla",source/"normalize_bins.R",raw,"reg_raw","A",5000,1,"None","negbinom",str(nb)+"/"],
            root/"A-negbinom.log")
    execute([rscript,"--vanilla",source/"HPRep.R",data,"A.normalized.txt","B.normalized.txt",1,5000,60000,"direct",12345],
            root/"direct.log")


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--source",type=Path,required=True)
    parser.add_argument("--rscript",default="Rscript")
    args=parser.parse_args()
    target=args.out.resolve()
    target.mkdir(parents=True,exist_ok=False)
    prepare(target)
    direct(target,args.source.resolve(),args.rscript)
