"""Reconstruct the public R005 figure inputs and GLASS longitudinal cohort on the study host."""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import subprocess
import tarfile
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.etree import ElementTree as ET


def write(path, header, rows):
    with path.open("w", newline="") as out:
        table = csv.writer(out, delimiter="\t", lineterminator="\n")
        table.writerow(header)
        table.writerows(rows)


def workbook(path):
    ns = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        root = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for row in root.findall(".//x:row", ns)[2:]:
            values = {}
            for cell in row.findall("x:c", ns):
                value = cell.findtext("x:v", "", ns)
                values[re.match("[A-Z]+", cell.get("r"))[0]] = strings[int(value)] if cell.get("t") == "s" else value
            yield [values.get(key, "") for key in "ABCF"]


def figure_inputs(root):
    inputs = root / "inputs"
    inputs.mkdir(exist_ok=True)
    source = json.loads((root / "refs/Fig3A.ipynb").read_text())
    cell = next(c for c in source["cells"] if "".join(c.get("source", [])).strip() == "sims['both'].value_counts()")
    text = "".join(cell["outputs"][0]["data"]["text/plain"])
    parsed = [re.fullmatch(r"(.+?) > (.+?)\s+(\d+)", line.strip()) for line in text.splitlines()]
    rows = [m.groups() for m in parsed if m]
    assert len(rows) == 7 and sum(int(row[2]) for row in rows) == 91
    write(inputs / "transitions.tsv", ["amplicon_classification_1", "amplicon_classification_2", "count"], rows)
    # Literal labels in R005 Figure 3b, publisher PDF page 5.
    write(inputs / "retention.tsv", ["timepoint","class","shared","total"],
          [("T1","ecDNA",30,55),("T1","ChrAmp",46,288),("T2","ecDNA",30,61),("T2","ChrAmp",46,197)])
    write(inputs / "calls.tsv", ["analysis_type","sample_id","amplicon_index","amplicon_classification"],
          workbook(root / "refs/R005.xlsx"))
    # Literal raster counts from P011 Extended Data Fig. 10e, PDF p. 37.
    write(inputs / "junctions.tsv", ["class","repeat_breakpoints","breakpoints"],
          [("BFB",23,5134),("Complex-non-cyclic",84,28422),("Linear",56,18040),("ecDNA",134,28682)])


def restore_graphs(root):
    # Extract only regular graph/cycle files via basename, never archive paths.
    graphdir = root / "graphs"
    graphdir.mkdir(exist_ok=True)
    manifest = []
    names = set()
    with tarfile.open(root / "refs/GLASS.tar.gz") as archive:
        for member in archive:
            if not member.isfile():
                continue
            name = Path(member.name).name
            if member.name.endswith("all_cutoff_passed_tumor12-manifest-20240821.csv"):
                manifest = list(csv.DictReader(io.TextIOWrapper(archive.extractfile(member))))
            if "/files/" in member.name and re.search(r"_amplicon\d+_(graph|cycles)\.txt$", name):
                dest = graphdir / name
                data = archive.extractfile(member).read()
                if name in names:
                    raise ValueError(f"Duplicate archive basename {name}")
                names.add(name)
                if dest.exists():
                    if hashlib.sha256(dest.read_bytes()).digest() != hashlib.sha256(data).digest():
                        raise ValueError(f"Previous extracted member differs: {name}")
                else:
                    dest.write_bytes(data)
    assert len(manifest) == 140
    return manifest


def glass(root, runtime):
    members = restore_graphs(root)
    collected = defaultdict(list)
    for r in members:
        tumor = r["tm_object_id"]
        code = tumor.split("-")[3]
        if code == "TP":
            order = 0
        elif re.fullmatch(r"R\d+", code):
            order = int(code[1:])
        else:
            raise ValueError(code)
        collected[r["patient_barcode"]].append((order,tumor,r["aa_barcode"]))
    patient_samples = {}
    for patient,visits in collected.items():
        ordered = sorted(visits)
        if len(ordered) != 2 or ordered[0][0] == ordered[1][0]:
            raise ValueError(f"Expected two distinct collection stages for {patient}")
        patient_samples[patient] = dict(zip(("T1","T2"),[v[1:] for v in ordered]))
    assert len(patient_samples) == 70
    released = {(s,a):c for analysis,s,a,c in workbook(root/"refs/R005.xlsx")
                if analysis == "multi timepoint" and c != "#N/A"}
    assays = {}
    jobs = []
    w = root/"stock"
    w.mkdir(exist_ok=True)
    for ordinal,(patient,times) in enumerate(sorted(patient_samples.items()),1):
        files = []
        for time,(sample,barcode) in sorted(times.items()):
            for graph in sorted((root/"graphs").glob(barcode+"_amplicon*_graph.txt")):
                name = graph.name.removesuffix("_graph.txt")
                cycles = graph.with_name(name+"_cycles.txt")
                assert cycles.is_file()
                cls = released.get((sample, name.split("_")[-1]), "Unreported")
                assays[name] = (patient,time,cls)
                files.append((barcode,cycles,graph))
        if files:
            folder = w/f"pair{ordinal:03d}"
            folder.mkdir()
            (folder/"input.txt").write_text("".join("\t".join(map(str,f))+"\n" for f in files))
            jobs.append(folder)
    def run(folder):
        cmd = [runtime/"bin/python",runtime/"amplicon_similarity.py","--ref","GRCh37",
               "-i",folder/"input.txt","-o",folder/"out"]
        env = dict(os.environ, AA_DATA_REPO=str(runtime/"data-repo"),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
        with (folder/"stock.log").open("w") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,env=env,cwd=folder,check=True)
        return list(csv.DictReader((folder/"out_amplicon_similarity_scores.tsv").open(),delimiter="\t"))
    with ThreadPoolExecutor(max_workers=2) as pool:
        outputs = list(pool.map(run,jobs))
    retained = []
    same_time = 0
    for bank in outputs:
        for row in bank:
            a,b = row["Amp1"],row["Amp2"]
            assert assays[a][0] == assays[b][0]
            if assays[a][1] == assays[b][1]:
                same_time += 1
                continue
            if assays[a][1] == "T2":
                a,b = b,a
            retained.append((a,b,assays[a][2],assays[b][2],row["SimScorePvalue"]))
    write(root/"inputs/glass-pairs.tsv",["Amp1","Amp2","amplicon_classification_1","amplicon_classification_2","SimScorePvalue"],retained)
    write(root/"inputs/glass-amplicons.tsv",["amplicon","patient","timepoint","class"],
          [(name,*v) for name,v in sorted(assays.items())])
    receipt = dict(patients=len(patient_samples),samples=len(members),amplicons=len(assays),stock_invocations=len(jobs),
                   same_time_scores_excluded=same_time,cross_time_scores=len(retained),
                   reference="GRCh37; numeric graph and mask contigs",
                   workbook_labels=dict(Counter(v[2] for v in assays.values())))
    (root/"glass.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--runtime", type=Path, help="Original 0.4.11 software and GRCh37 mask directory")
    args = parser.parse_args()
    figure_inputs(args.stage)
    if args.runtime:
        glass(args.stage,args.runtime)
