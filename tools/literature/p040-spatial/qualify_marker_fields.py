"""Qualify native marker measurements against independent R reductions on deposited human imaging fields."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np
import tifffile


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def qualify_field(source, temp, java, jar):
    temp.mkdir()
    layout = list(rows(source/"layout.tsv"))
    height, width = int(layout[0]["height"]), int(layout[0]["width"])
    shape = (height, width)
    mask = np.fromfile(source/"mask.i32", dtype="<i4").reshape(shape)
    assert mask.min() >= 0
    # Integer mask IDs and unscaled source marker values remain exact in the uncompressed TIFFs.
    tifffile.imwrite(temp/"mask.tif", mask.astype("uint32"), photometric="minisblack", metadata=None)
    with (temp/"channels.tsv").open("x", encoding="utf8", newline="") as out:
        sheet = csv.writer(out, delimiter="\t", lineterminator="\n")
        sheet.writerow(("marker","image","page"))
        for i, item in enumerate(layout):
            channel = np.fromfile(source/item["file"], dtype="<f8").reshape(shape)
            name = f"channel-{i+1}.tif"
            tifffile.imwrite(temp/name, channel, photometric="minisblack", metadata=None)
            sheet.writerow((item["marker"], name, 1))
    result = temp/"review"
    command = [java, "-Xmx2g", "-jar", str(jar), "cytomapper", "marker-review",
               "--mask",str(temp/"mask.tif"),"--channels",str(temp/"channels.tsv"),"--labels",str(source/"labels.tsv"),
               "--out",str(result),"--no-config","--no-log"]
    r = subprocess.run(command, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"{source.name}: {r.returncode} {r.stderr} {r.stdout}")
    expected = {(row["cell_id"],row["marker"]):row for row in rows(source/"expected.tsv")}
    count = 0
    max_error = {"mean":0.0,"median":0.0}
    for row in rows(result/"markers.tsv"):
        original = expected.pop((row["cell_id"],row["marker"]))
        assert row["pixels"]==original["pixels"] and row["phenotype"]==original["phenotype"], (source.name, row["cell_id"])
        for field in max_error:
            a,b=float(row[field]),float(original[field])
            max_error[field]=max(max_error[field], abs(a-b))
            assert math.isclose(a,b,rel_tol=1e-12,abs_tol=1e-12),(source.name,row["cell_id"],field,a,b)
        count+=1
    assert not expected
    ids, sizes = np.unique(mask[mask>0], return_counts=True)
    area = dict(zip(map(int,ids), map(int,sizes)))
    labels = {int(r["cell_id"]):r["phenotype"] for r in rows(source/"labels.tsv")}
    seen, states = set(), Counter()
    for row in rows(result/"mask-labels.tsv"):
        i = int(row["cell_id"])
        assert i not in seen
        seen.add(i)
        state = "matched" if i in labels and i in area else "mask_only" if i in area else "annotation_only"
        assert row["status"] == state and row["phenotype"]==labels.get(i,"NA") and int(row["mask_pixels"])==area.get(i,0)
        states[state]+=1
    assert seen == area.keys()|labels.keys()
    return dict(roi=source.name, dimensions=[width,height],channels=len(layout),objects=len(area),
                labelled_cells=len(labels),object_marker_rows=count,foreground_pixels=sum(area.values()),
                label_status_counts=dict(states),maximum_absolute_error=max_error,
                original_measurements_sha256=sha(source/"expected.tsv"),native_measurements_sha256=sha(result/"markers.tsv"),
                warnings=(result/"WARNINGS.md").is_file())


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","exports","work","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--java",default="java")
    a=p.parse_args()
    a.work.mkdir()
    fields=json.loads((a.exports/"fields.json").read_bytes())
    cases=[qualify_field(a.exports/roi,a.work/roi,a.java,a.jar.resolve()) for roi in fields]
    result=dict(status="PASS",jar_sha256=sha(a.jar),numpy=np.__version__,tifffile=tifffile.__version__,
                source_sample_type="IEEE-754 double",cases=cases,field_count=len(cases),
                object_marker_rows=sum(r["object_marker_rows"] for r in cases),
                measured_foreground_pixels=sum(r["foreground_pixels"] for r in cases))
    with a.out.open("x",encoding="utf8") as out:
        json.dump(result,out,indent=2)
        out.write("\n")
