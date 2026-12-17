# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent full-resolution numerical controls for spin-tracks. Runs offline."""
import argparse
import csv
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
from struct import pack
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import zlib


def require(value, label):
    if not value:
        raise ValueError(label)


def invoke(root, args, tag, missing, expected=0):
    cmd=[args.java.resolve(), "-Xmx128m", "-jar", args.jar.resolve(), "spin-tracks", "enrich",
         "--input", "states.bed.gz", "--sizes", "sizes", "--assembly", "hg38",
         "--tracks", "tracks.tsv", "--out", tag, "--missing", missing, "--no-config", "--no-log"]
    p=subprocess.run(cmd, cwd=root, capture_output=True, text=True, errors="replace", timeout=180)
    dest=root/tag
    require(p.returncode==expected, f"{tag} {p.returncode}\n{p.stdout}\n{p.stderr}")
    require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"]==expected, "status")
    if expected:
        marker="FAIL2" if expected==2 else "SKIP3"
        require(marker in p.stderr and marker in (dest/"WARNINGS.md").read_text(encoding="utf8"), "warning")
        require(not list(dest.glob("*.tsv")), "partial products")
    return dest


def make_bw(length, spans):
    # Single B+ tree leaf and cirTree leaf, one compressed bedGraph section.
    tree=pack("<IIIIQQBBH4sII", 0x78ca8c91, 256, 4, 8, 1, 0, 1, 0, 1, b"chr1", 0, length)
    raw=pack("<IIIIIBBH", 0, spans[0][0], spans[-1][1], 0, 0, 1, 0, len(spans))
    raw+=b"".join(pack("<IIf", a, b, x) for a,b,x in spans)
    block=zlib.compress(raw)
    data=104+len(tree)
    index=data+8+len(block)
    first,end=spans[0][0],spans[-1][1]
    header=pack("<IHHQQQHHQQIQ", 0x888ffc26, 4, 0, 104, data, index, 0, 0, 0, 64, len(raw), 0)
    summary=pack("<Qdddd",sum(b-a for a,b,x in spans),min(x for a,b,x in spans),max(x for a,b,x in spans),
                 math.fsum(x*(b-a) for a,b,x in spans),math.fsum(x*x*(b-a) for a,b,x in spans))
    idx=pack("<IIQIIIIQII", 0x2468ace0, 256, 1, 0, first, 0, end, index, 1, 0)
    idx+=pack("<BBHIIIIQQI", 1, 0, 1, 0, first, 0, end, data+8, len(block), 0x888ffc26)
    return header+summary+tree+pack("<Q",1)+block+idx


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def synthetic(root, args):
    states="chr1\t0\t2\tA\nchr1\t3\t7\tB\nchr1\t7\t9\tA\nchr1\t9\t13\tC\n"
    (root/"states.bed.gz").write_bytes(gzip.compress(states.encode()))
    (root/"sizes").write_text("chr1\t14\n",encoding="utf8")
    spans=[(0,1,0.25),(1,5,2),(6,8,0),(8,9,4),(9,11,0.125),(13,14,16)]
    (root/"x.bw").write_bytes(make_bw(14,spans))
    (root/"x.bg.gz").write_bytes(gzip.compress("".join(f"chr1\t{a}\t{b}\t{x}\n" for a,b,x in spans).encode()))
    label="AA.BBBBAACCCC."
    vals=[0.25,2,2,2,2,None,0,0,4,0.125,0.125,None,None,16]
    manifest="mark\tsource\tpath\nbw\tcontrol\tx.bw\nbg\tcontrol\tx.bg.gz\n"
    (root/"tracks.tsv").write_text(manifest,encoding="utf8")
    for missing in ("covered","zero"):
        def avg(subset):
            kept=[v if v is not None else 0 for v in subset if v is not None or missing=="zero"]
            return sum(kept)/len(kept)
        out=invoke(root,args,missing,missing)
        rows=read(out/"enrichment.tsv")
        require(len(rows)==6 and {row["mark"] for row in rows}=={"bg","bw"},"manifest")
        for row in rows:
            subset=[v for c,v in zip(label,vals) if c==row["state"]]
            require(int(row["covered_bp"])==len(subset)-subset.count(None),"coverage")
            require(float(row["state_mean"])==avg(subset),"state mean")
            require(float(row["genome_mean"])==avg(vals),"genome mean")
            target=math.log2(avg(subset)/avg(vals))
            require(abs(float(row["log2_enrichment"])-target)<1e-13,"per-base enrichment")
    invoke(root,args,"strict","error",2)
    (root/"tracks.tsv").write_text(manifest+"unknown\tcontrol\tabsent.bw\n", encoding="utf8")
    invoke(root,args,"absent","covered",3)

def controls(root, args):
    source=args.source/"SPIN_JAWG.zip"
    sha=sha256(source.read_bytes()).hexdigest()
    require(sha=="2a724e3709bd99c0ae93a99b60afb4b15abb5d6138105e8b93196b171f15e62b","SPIN author archive")
    with ZipFile(source) as z:
        def table(name):
            text=z.read("SPIN_JAWG/data/"+name).decode("utf8")
            return [line.split("\t") for line in text.splitlines()]
        bins=table("test_bin_chr1.bed")
        data=table("test_input_chr1.txt")
    require(len(bins)==len(data)==9238, "author rows")
    # The example contains features, not Avocado values or fitted states.
    # Use squared feature amplitudes and deterministic groups only as numerical controls.
    names=["group"+str(i+1) for i in range(9)]
    length=int(bins[-1][2])
    width=[int(b)-int(a) for chrom,a,b,idx in bins]
    group=[i%9 for i in range(len(bins))]
    (root/"sizes").write_text(f"chr1\t{length}\n", encoding="utf8")
    with gzip.open(root/"states.bed.gz","wt",encoding="utf8") as f:
        for (chrom,a,b,idx),g in zip(bins,group):
            f.write(f"{chrom}\t{a}\t{b}\t{names[g]}\n")
    manifest="mark\tsource\tpath\n"
    expected={}
    for j in range(4):
        mark=f"control{j+1}"
        manifest+=f"{mark}\tSPIN-JAWG-square\t{mark}.bw\n"
        values=[float(row[j])**2 for row in data]
        spans=[(int(a),int(b),x) for (chrom,a,b,idx),x in zip(bins,values)]
        (root/(mark+".bw")).write_bytes(make_bw(length,spans))
        from struct import unpack
        vals=[unpack("<f",pack("<f",x))[0] for x in values]
        genome=math.fsum(v*w for v,w in zip(vals,width))/sum(width)
        for k,name in enumerate(names):
            avg=math.fsum(v*w for v,w in zip(vals[k::9],width[k::9]))/sum(width[k::9])
            expected[(mark,name)]=math.log2(avg/genome)
    (root/"tracks.tsv").write_text(manifest, encoding="utf8")
    out=invoke(root,args,"control","covered")
    scores=read(out/"enrichment.tsv")
    matrix=read(out/"heatmap.tsv")
    flat={(m["mark"],s):float(m[s]) for m in matrix for s in names}
    result={(r["mark"],r["state"]):float(r["log2_enrichment"]) for r in scores}
    require(result.keys()==expected.keys() and result==flat and len(scores)==36, "matrix dimensions")
    maxerr=max(abs(expected[key]-result[key]) for key in expected)
    require(maxerr<1e-12,"author input comparison")
    return dict(author_archive_sha256=sha, bins=len(bins), covered_bp=sum(width), tracks=4,
                control_enrichments=len(result), max_absolute_error=maxerr,
                control_scope="squared example features and synthetic labels, no Avocado data")


def main():
    p=argparse.ArgumentParser()
    for name in ("source","java","jar","out"):
        p.add_argument("--"+name,type=Path,required=True)
    args=p.parse_args()
    with TemporaryDirectory(dir=args.source) as d:
        synthetic(Path(d),args)
        report=controls(Path(d),args)
    report.update(jar_sha256=sha256(args.jar.read_bytes()).hexdigest(),
                  synthetic_checks=12, missing_input=3, incomplete_coverage_strict=2)
    with args.out.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
