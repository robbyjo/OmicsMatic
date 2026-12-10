"""Compare the native 4DN study union with deposited and original whole-genome calls."""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"maps"))
from study_union import CODE_SHA, settings


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def records(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path,"rb") as stream:
        return Counter(line.rstrip(b"\r\n") for line in stream)


def coordinates(rows):
    result = Counter()
    for line,n in rows.items():
        result[b"\t".join(line.split(b"\t")[:6])] += n
    return result


def run(jar, where, selected):
    where.mkdir()
    manifest = where/"sources.tsv"
    with manifest.open("x",encoding="utf-8",newline="") as stream:
        writer = csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow(["platform","bedpe"])
        writer.writerows(selected)
    with (where/"run.log").open("xb") as log:
        subprocess.run(["java","-Xmx2g","-jar",str(jar),"peakachu","study-union",
                        "--manifest",str(manifest),"--out",str(where/"results")],
                       cwd=where,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=3600)
    return where/"results/union.bedpe"


def compare(cell, config, args, receipt):
    ref = args.sources
    inputs = [(label,ref/name) for label,name in zip(config["names"],config["fil_list"],strict=True)]
    assert len(inputs)==19
    original = args.direct/config["outfil"]
    deposited = ref/f"P003-{cell}-released-union.bedpe.gz"
    output = run(args.jar,args.out/(cell+"-all"),inputs)
    if output.read_bytes() != original.read_bytes():
        raise ValueError("Native and original Python ordering or content differ for "+cell)
    actual,published = records(output),records(deposited)
    if published!=actual or sum(actual.values()) != {"H1":141365,"HFF":146140}[cell]:
        raise ValueError("Deposited loop coordinates, multiplicities or platform labels differ for "+cell)
    labels = Counter()
    for row,n in actual.items():
        for label in row.split(b"\t")[6].decode().split(","):
            labels[label] += n
    removed = [pair for pair in inputs if pair[1].name.endswith(".peakachu.clustered.5kb.bedpe")]
    assert len(removed)==1
    withheld = run(args.jar,args.out/(cell+"-omit-5kb-PLAC"),[pair for pair in inputs if pair!=removed[0]])
    reduced = records(withheld)
    all_coords,reduced_coords = coordinates(actual),coordinates(reduced)
    return {"source_count":len(inputs),"native_rows":sum(actual.values()),"released_rows":sum(published.values()),
            "source_inputs":[receipt[p.name] for label,p in inputs],
            "native_sha256":digest(output),"original_sha256":digest(original),"released_reference":receipt[deposited.name],
            "byte_identical_to_python":True,"all_released_coordinate_and_label_records_match":True,
            "platform_counts":dict(labels),"omitted_single_input":removed[0][1].name,
            "rows_after_omission":sum(reduced.values()),"omission_sha256":digest(withheld),
            "coordinates_only_in_full":sum((all_coords-reduced_coords).values()),
            "coordinates_only_after_omission":sum((reduced_coords-all_coords).values()),
            "labeled_records_only_in_full":sum((actual-reduced).values()),
            "labeled_records_only_after_omission":sum((reduced-actual).values())}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("sources","reference-manifest","direct","jar","out"):
        parser.add_argument("--"+name,type=lambda s:Path(s).resolve(),required=True)
    args = parser.parse_args()
    rows = json.loads(args.reference_manifest.read_bytes())["objects"]
    source = args.sources/"P003-combine.py"
    if digest(source) != CODE_SHA:
        raise ValueError("Unexpected union source version")
    h1,hff,_ = settings(source.read_text())
    names = set(h1["fil_list"]+hff["fil_list"]+["P003-combine.py","P003-H1-released-union.bedpe.gz","P003-HFF-released-union.bedpe.gz"])
    assert len(names) == 41
    receipt = {}
    for r in rows:
        if r["name"] in names:
            p = args.sources/r["name"]
            if digest(p)!=r["sha256"] or p.stat().st_size!=r["bytes"] or not r["full_generation_readback_verified"]:
                raise ValueError("Changed study reference "+r["name"])
            receipt[r["name"]] = {k:r[k] for k in ("name","source","sha256","bytes","uri","generation")}
    if set(receipt)!=names:
        raise ValueError("Missing reference generation")
    args.out.mkdir()
    result = {"scope":"Native study-specific downstream union","source_script":receipt["P003-combine.py"],
              "status":"PASS","jar_sha256":digest(args.jar),"referenced_objects":len(names),
              "restored_reference_bytes":sum(r["bytes"] for r in receipt.values()),
              "cell_lines":{k:compare(k,v,args,receipt) for k,v in [("H1",h1),("HFF",hff)]}}
    (args.out/"STUDY-UNION.json").write_text(json.dumps(result,indent=2)+"\n")
    for k,v in result["cell_lines"].items():
        print(k,v["native_rows"],"matched, after 5-kb PLAC omission",v["rows_after_omission"])


if __name__ == "__main__":
    main()
