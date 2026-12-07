"""Compare true categorical tip annotations, geometry, colour lookup and PNG to ggtree 3.2.1."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

def digest(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("rda","rscript","jar","work","out"):
        ap.add_argument("--"+k,type=lambda s:Path(s).resolve(),required=True)
    a=ap.parse_args()
    a.work.mkdir()
    with (a.work/"direct.log").open("wb") as log:
        subprocess.run([a.rscript,"--vanilla",Path(__file__).with_name("original_categories.R"),a.rda,a.work],
                       stdout=log,stderr=subprocess.STDOUT,check=True,timeout=240)
    output=a.work/"packaged"
    with (a.work/"package.log").open("wb") as log:
        subprocess.run(["java","-jar",a.jar,"ggtree","render-original","--tree",a.work/"primate-subtree.nwk",
                        "--heatmap",a.work/"categorical.tsv","--offset","0.15","--width","0.4","--format","png",
                        "--rscript",a.rscript,"--out",output],stdout=log,stderr=subprocess.STDOUT,check=True,timeout=240)
    assert digest(a.work/"direct-heatmap.tsv")==digest(output/"heatmap.tsv")
    direct=read(a.work/"direct-tiles.tsv")
    packaged=[row for row in read(output/"tree-layers.tsv") if row["geom"]=="GeomTile"]
    assert len(direct)==len(packaged)==32
    for arow,brow in zip(direct,packaged):
        assert all(brow[k]==v for k,v in arow.items())
    cells=read(output/"heatmap.tsv")
    assert len({r["lab"] for r in cells})==16 and {r["variable"] for r in cells}=={"genus","specific_epithet"}
    assert digest(a.work/"direct.png")==digest(output/"tree.png")
    a.out.write_text(json.dumps({"status":"PASS","jar_sha256":digest(a.jar),"upstream":"3.2.1",
        "source":"geiger 2.0.11 primates.rda first 16 taxa in source order",
        "source_rda_sha256":digest(a.rda),"tree_tips":16,"published_taxon_name_fields":2,"categorical_tiles":32,
        "distinct_source_categories":len({r["value"] for r in cells}),"distinct_original_fills":len({r["fill"] for r in direct}),
        "all_tile_values_and_coordinates_identical":True,"all_original_built_tile_fields_identical":True,
        "complete_png_byte_identical":True,"png_sha256":digest(output/"tree.png")},indent=2)+"\n")
if __name__=="__main__":
    main()
