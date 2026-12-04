"""Compare the packaged CLI to pyBigWig 0.3.23 and LaDDR v1.0.0 on restored public tracks.

Run in a new scratch directory with inputs/ (see REFERENCE-GCS.json) and omicsmatic.jar.
Include the pinned LaDDR src directory on PYTHONPATH alongside its Python dependencies.
"""
import csv
import gzip
import hashlib
import json
import math
import random
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from laddr.coverage import prepare_coverage


def cli(*arguments, failure=False):
    result = subprocess.run(["java", "-Xmx1g", "-jar", "omicsmatic.jar", "pybigwig", *map(str, arguments)],
                            capture_output=True, text=True)
    wanted = 2 if failure else 0
    if result.returncode != wanted or (failure and "ERROR" not in result.stderr):
        raise RuntimeError(str(arguments) + "\n" + result.stdout + result.stderr)
    return result


def value(text):
    return None if text == "NA" else float(text)


def matches(a, b):
    if a is None or b is None:
        return a is b
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)


def fly_study(work):
    sizes = [(chrom[3:], int(end)) for chrom, end in csv.reader(open("inputs/dm6.chrom.sizes"), delimiter="\t")
             if chrom in {"chr2L", "chr2R", "chr3L", "chr3R", "chr4", "chrX", "chrY"}]
    size_file = work / "fly.sizes"
    size_file.write_text("".join(f"{c}\t{n}\n" for c, n in sizes))
    track = "inputs/KC_G.bw"
    native = work / "windows.tsv"
    cli("windows", "--sizes", size_file, "--track", track, "--width", 500, "--step", 50, "--out", native)
    total = checked = differences = no_signal = 0
    selected = []
    with pyBigWig.open(track) as bw, native.open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        for chrom, length in sizes:
            for start in range(0, length - 499, 50):
                row = next(rows)
                assert (row["chrom"], int(row["start"]), int(row["end"])) == (chrom, start, start+500)
                mean = value(row["mean"])
                no_signal += mean is None
                if total % 997 == 0 or start == 0 or start+550 > length:
                    default = bw.stats(chrom,start,start+500)[0]
                    exact = bw.stats(chrom,start,start+500,exact=True)[0]
                    assert matches(default,mean), (chrom,start,default,mean)
                    differences += not matches(default,exact)
                    selected.append((chrom,start,start+500,exact))
                    checked += 1
                total += 1
        assert next(rows,None) is None
    assert total == 2750893 and differences > 0
    bed = work / "exact.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c,s,e,_ in reversed(selected)))
    result = work / "exact.tsv"
    cli("stats","--track",track,"--mode","exact","--bins",bed,"--out",result)
    with result.open() as f:
        for row, (c,s,e,expected) in zip(csv.DictReader(f,delimiter="\t"),reversed(selected),strict=True):
            assert matches(value(row["mean"]),expected) and row["chrom"]==c and int(row["start"])==s
    return dict(chromosomes=sizes,window_count=total,width=500,step=50,uncovered_default=no_signal,
                checked_in_each_mode=checked,default_different_from_exact=differences)


def matrix(work, tag, samples, rows):
    directory = work / tag
    directory.mkdir()
    manifest = pd.DataFrame(samples,columns=["sample","path"])
    manifest.to_csv(directory/"tracks.tsv",sep="\t",index=False)
    bed = directory / "batch_0.bed.gz"
    with gzip.open(bed,"wt") as f:
        f.writelines("\t".join(map(str,row))+"\n" for row in rows)
    depths = []
    for path in manifest["path"]:
        with pyBigWig.open(path) as bw:
            depths.append(bw.header()["sumData"])
    median = float(np.median(depths))
    prepare_coverage(manifest,directory,[0],[],directory/"original",median_coverage=median)
    target = directory / "java.tsv"
    result = cli("laddr","--manifest",directory/"tracks.tsv","--bins",bed,"--out",target)
    native = pd.read_csv(target,sep="\t",index_col=["gene_id","pos"])
    reference = np.load(directory/"original/batch_0.npy")
    index = pd.read_csv(directory/"original/batch_0.bins.tsv.gz",sep="\t",index_col=[0,1]).index
    assert native.index.equals(index) and list(native.columns)==manifest["sample"].tolist()
    np.testing.assert_allclose(native.to_numpy(),reference,rtol=1e-13,atol=1e-13)
    return dict(cells=reference.size,rows=len(rows),samples=manifest["sample"].tolist(),depths=depths,
                median=median,maximum_absolute_error=float(np.max(np.abs(native.to_numpy()-reference))),
                warning=result.stderr.strip())


def run(work):
    fly = fly_study(work)
    # Analyst-selected GRCh38 regions for this cross-engine comparison.
    rows = [(chrom, start + i*50, start + (i+1)*50, f"{name}_{i*50}_{(i+1)*50}")
            for chrom,start,name in [("chr7",5527000,"region_chr7"),("chr1",198638000,"region_chr1"),
                                     ("chr12",6534000,"region_chr12"),("chr11",5225500,"region_chr11")]
            for i in range(160)]
    random.Random(173).shuffle(rows)
    human = matrix(work,"geuvadis",[(sample,str(Path("inputs",run+".bw").resolve()))
                    for sample,run in [("HG00096","ERR188040"),("HG00097","ERR188231")]],rows)
    controls = []
    for name,levels in [("a",[1.25,0.0,1.75]),("b",[8.5,0.0,2.25]),("zero",[0.,0.,0.])]:
        path = (work/(name+".bw")).resolve()
        with pyBigWig.open(str(path),"w") as bw:
            bw.addHeader([("chrT",500)])
            bw.addEntries(["chrT"]*3,[20,37,59],ends=[23,40,61],values=levels)
        controls.append((name,str(path)))
    empty = (work/"empty.bw").resolve()
    with pyBigWig.open(str(empty),"w") as bw:
        bw.addHeader([("chrT",500)])
    controls.append(("empty",str(empty)))
    bounded = matrix(work,"controls",controls,[("chrT",10,44,"test_gene_0_34"),("chrT",61,85,"test_gene_34_58"),
                                                ("chrT",20,61,"other_4_45"),("chrT",37,39,"measured_zero_0_2")])
    bad = work/"bad.bed"
    bad.write_text("chrT\t10\t38\nmissing\t1\t2\n")
    output = work/"rejected.tsv"
    cli("stats","--track",controls[0][1],"--bins",bad,"--out",output,failure=True)
    assert not output.exists()
    bad.write_text("chrT\t0\t501\n")
    cli("stats","--track",controls[0][1],"--bins",bad,"--out",output,failure=True)
    assert not output.exists()
    bad.write_text("chrT\t0\t20\n")
    output.write_text("keep\n")
    cli("stats","--track",controls[0][1],"--bins",bad,"--out",output,failure=True)
    assert output.read_text()=="keep\n"
    assert "uncovered" in bounded["warning"] and "Zero depth" in bounded["warning"]
    return dict(pyBigWig=pyBigWig.__version__,laddr_revision="2addf6febbeb652562630621ba09cad5b626a29d",
                fly=fly,geuvadis=human,controlled_matrix=bounded,
                failure_controls=["unknown chromosome after a valid row","interval outside chromosome","existing output preserved"])


if __name__ == "__main__":
    work = Path("checks")
    work.mkdir()
    report = run(work)
    with open("omicsmatic.jar","rb") as jar:
        report["packaged_jar_sha256"]=hashlib.file_digest(jar,"sha256").hexdigest()
    Path("QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
