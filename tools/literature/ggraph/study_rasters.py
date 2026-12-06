"""Compare four fixed-seed dense liver renders and independently render the node and edge marks."""
import argparse
import csv
import hashlib
from itertools import combinations
import json
from pathlib import Path
import subprocess

from study_compare import compare, png, table


def execute(command, output):
    if not output.exists():
        with output.with_suffix(".log").open("x") as log:
            subprocess.run(list(map(str,command)),stdout=log,stderr=subprocess.STDOUT,check=True)
    assert (output/"graph.png").stat().st_size > 0


def main(a):
    a.out.mkdir(mode=0o700,parents=True,exist_ok=True)
    with a.jar.open("rb") as stream:
        assert hashlib.file_digest(stream,"sha256").hexdigest()==a.sha256
    original2=a.repeat_original or a.out/"direct-repeat"
    packaged2=a.repeat_packaged or a.out/"packaged-repeat"
    direct_marks=a.out/"direct-marks"; packaged_marks=a.out/"packaged-marks"
    nodes=a.inputs/"nodes.tsv"; edges=a.inputs/"edges.tsv"
    blank=a.out/"nodes-with-empty-label.tsv"
    if not blank.exists():
        with nodes.open() as src,blank.open("x") as dest:
            reader=csv.reader(src,delimiter="\t")
            writer=csv.writer(dest,delimiter="\t",lineterminator="\n")
            writer.writerow(next(reader)+["empty_label"])
            for row in reader:
                writer.writerow(row+[""])
    direct=[a.rscript,"--vanilla",Path(__file__).with_name("study_original.R"),a.inputs,"p100-fig4d"]
    def packaged(node_file, output, extra=()):
        return ["java","-Xmx1g","-jar",a.jar,"ggraph","render-original","--nodes",node_file,"--edges",edges,
                "--style","p100-fig4d","--rscript",a.rscript,"--seed",1,"--format","png","--width",10,
                "--height",10,"--dpi",150,*extra,"--out",output]
    execute(direct+[original2,1],original2)
    execute(packaged(nodes,packaged2),packaged2)
    execute(direct+[direct_marks,1,"omit-text"],direct_marks)
    execute(packaged(blank,packaged_marks,["--node-label","empty_label"]),packaged_marks)
    runs={"direct_1":a.original,"direct_2":original2,"packaged_1":a.packaged,"packaged_2":packaged2}
    pairs={}
    for (name,first),(other,second) in combinations(runs.items(),2):
        layers={f:compare(table(first/(f+".tsv")),table(second/(f+".tsv")))["passed"]
                for f in ("layout","edge-paths","node-points","node-labels")}
        pairs[name+"__"+other]=dict(all_four_source_layer_tables_equal=all(layers.values()),
                                     **png(first/"graph.png",second/"graph.png"))
    marks=png(direct_marks/"graph.png",packaged_marks/"graph.png")
    original_text=table(direct_marks/"node-labels.tsv");package_text=table(packaged_marks/"node-labels.tsv")
    assert all(not row["label"] for row in original_text+package_text)
    summary=dict(jar_sha256=a.sha256,seed=1,original_ggrepel="0.9.5",max_time_seconds=.5,
                 max_iterations=10000,repel_seed_argument="original default NA",fixed_seed_pairs=pairs,
                 node_and_edge_marks_with_text_omitted=marks,
                 passed=marks["pixel_identical"] and all(x["all_four_source_layer_tables_equal"] for x in pairs.values()))
    (a.out/"paper-raster-repeat.json").write_text(json.dumps(summary,indent=2)+"\n")
    return summary["passed"]


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","rscript","inputs","original","packaged","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    for name in ("repeat-original","repeat-packaged"):
        parser.add_argument("--"+name,type=Path)
    parser.add_argument("--sha256",required=True)
    raise SystemExit(0 if main(parser.parse_args()) else 2)
