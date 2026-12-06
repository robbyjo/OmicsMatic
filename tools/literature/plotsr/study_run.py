"""Compare complete, independently prepared study alignments through original and packaged plotsr."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree as ET

from PIL import Image, ImageChops
import original_blocks


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def command(cmd, folder, logfile, env):
    with (folder / logfile).open("xb") as log:
        subprocess.run([str(v) for v in cmd],cwd=folder,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)


def compare(args):
    out=args.out.absolute()
    out.mkdir()
    genomes=out/"genomes.txt"
    genomes.write_text(str(args.reference.absolute())+"\t"+args.names[0]+"\n"+
                       str(args.query.absolute())+"\t"+args.names[1]+"\n")
    options=["--genomes",str(genomes),"--sr",str(args.syri.absolute()),"-s",str(args.minimum)]
    python=Path(sys.executable).absolute()
    env=dict(os.environ,MPLCONFIGDIR=str(out/"mpl"),MPLBACKEND="Agg",OPENBLAS_NUM_THREADS="1",
             PYTHONHASHSEED="0",SOURCE_DATE_EPOCH="1609459200")
    command([python.with_name("plotsr"),*options,"-b","agg","-o",out/"direct.png"],out,"original.log",env)
    original_blocks.CASES["study"]=options
    previous=Path.cwd()
    try:
        os.chdir(out)
        original_blocks.capture("study",out/"upstream-geometry.json")
    finally:
        os.chdir(previous)
    raw=json.loads((out/"upstream-geometry.json").read_text())
    assert raw["original_draw_status"]=="PASS"
    cli=["java","-jar",str(args.jar.absolute()),"plotsr"]
    for mode in ("render","draw","inspect"):
        flags=["--python",python,"--format","png"] if mode=="render" else []
        command([*cli,mode,*options,*flags,"--out",out/mode],out,mode+".log",env)
    with Image.open(out/"direct.png") as ref, Image.open(out/"render/plot.png") as cmp:
        assert ref.size==cmp.size and ref.getextrema()!=((255,255),)*len(ref.getbands())
        assert all(v==(0,0) for v in ImageChops.difference(ref.convert("RGBA"),cmp.convert("RGBA")).getextrema())
        dimensions=list(ref.size)
    for name in ("blocks.tsv","counts.tsv","homologs.tsv"):
        assert (out/"inspect"/name).read_bytes()==(out/"draw"/name).read_bytes()
    with (out/"inspect/blocks.tsv").open() as f:
        observed=list(csv.reader(f,delimiter="\t"))[1:]
    expected=[[str(v) for v in row] for row in raw["blocks"]]
    assert observed==expected
    with (out/"inspect/homologs.tsv").open() as f:
        groups=list(csv.DictReader(f,delimiter="\t"))
    for g in groups:
        genome,chrom=g["genome"],g["chromosome"]
        assert raw["groups"][g["group"]][int(g["genome_index"])-1]==chrom and raw["lengths"][genome][chrom]==int(g["length_bp"])
    svg=ET.parse(out/"draw/plot.svg")
    blocks=[n for n in svg.iter() if n.get("class")=="block"]
    assert len(blocks)==len(expected) and len(raw["paths"])==len(expected)
    # Untagged SyRI draws synteny on z-order zero and rearrangements on one.
    # SVG document order drives painter order; the selection table remains in
    # original dataframe order. Sorting is stable within each original layer.
    paint_order=sorted(expected,key=lambda r: r[9]!="SYN")
    for n,row in zip(blocks,paint_order):
        assert n.get("data-type")==row[9] and n.get("data-ref")==row[3] and n.get("data-query")==row[6]
        assert n.get("data-coordinates")==",".join([row[4],row[5],row[7],row[8]])
    with (out/"inspect/counts.tsv").open() as f:
        counts={r["type"]:int(r["blocks"]) for r in csv.DictReader(f,delimiter="\t")}
    actual=Counter(r[9] for r in expected)
    assert all(counts.get(k,0)==actual[k] for k in set(counts)|set(actual))
    rec={"status":"PASS","jar_sha256":sha(args.jar),"syri_table_sha256":sha(args.syri),
         "syri_table_rows":sum(1 for _ in args.syri.open()),"minimum_bp":args.minimum,
         "exit_codes":{"direct":0,"render":0,"inspect":0,"draw":0},"render_dimensions_pixels":dimensions,
         "direct_and_packaged_pixels_exact":True,"complete_original_blocks_exact":True,
         "homolog_lengths_and_groups_exact":True,"native_svg_block_coordinate_labels_exact":True,
         "blocks":len(observed),"type_counts":dict(sorted(actual.items()))}
    (out/"comparison.json").write_text(json.dumps(rec,indent=2)+"\n")
    return rec


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("reference","query","syri","jar","out"):
        parser.add_argument("--"+arg,required=True,type=Path)
    parser.add_argument("--names",nargs=2,required=True)
    parser.add_argument("--minimum",type=int,default=10000)
    compare(parser.parse_args())
