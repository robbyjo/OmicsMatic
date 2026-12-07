"""Audit two public GEUVADIS Salmon samples against P201's Ensembl 110 event annotation."""
import argparse
import csv
from collections import Counter
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess

SAMPLES = ("ERR188021", "ERR188088")
EVENT_TYPES = ("SE", "A3", "A5", "MX", "RI")
DNM3 = "ENSG00000197959;SE:1:172308839-172323329:172323340-172379018:+"
NORMALIZE = re.compile(r"^(ENST[0-9]+)\.[0-9]+(_PAR_Y)?$")


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def rows(path):
    with path.open() as f:
        yield from csv.reader(f, delimiter="\t")


def prepare(root):
    data = root / "tximportData/inst/extdata"
    matrix = root / "measured"
    matrix.mkdir(exist_ok=True)
    header = "\t".join(SAMPLES) + "\n"
    columns = []
    sources = []
    manifest = ["sample\tquant"]
    for sample in SAMPLES:
        directory = data / "salmon" / sample
        quant = directory / "quant.sf.gz"
        info = json.loads((directory / "cmd_info.json").read_text())
        assert info["salmon_version"] == "0.8.2" and info["index"] == "gencode.v27_salmon_0.8.2"
        with gzip.open(quant, "rt") as f:
            table = list(csv.DictReader(f, delimiter="\t"))
        ids = [r["Name"] for r in table]
        assert len(ids) == len(set(ids))
        columns.append({r["Name"]: r["TPM"] for r in table})
        sources.append(dict(sample=sample, transcript_rows=len(ids), quant_bytes=quant.stat().st_size,
                            quant_sha256=sha(quant), command_sha256=sha(directory / "cmd_info.json")))
        manifest.append(f"{sample}\t{os.path.relpath(quant, matrix)}")
    (matrix / "manifest.tsv").write_text("\n".join(manifest) + "\n")
    assert columns[0].keys() == columns[1].keys()
    for profile in ["exact", "ensembl-stable"]:
        seen = set()
        with (matrix / (profile + ".tsv")).open("w") as out:
            out.write(header)
            for name in columns[0]:
                key = NORMALIZE.sub(r"\1\2", name) if profile == "ensembl-stable" else name
                assert key not in seen, key
                seen.add(key)
                out.write("\t".join([key] + [col[name] for col in columns]) + "\n")
    ids = list(columns[0])
    (matrix/"inputs.json").write_text(json.dumps(dict(samples=sources,
        normalized_ids=sum(NORMALIZE.match(name) is not None for name in ids),
        source_package="Bioconductor tximportData 1.42.0", unchanged_ids=sum(not NORMALIZE.match(name) for name in ids)),indent=2)+"\n")


def annotation(root):
    # Only the five local event classes analyzed by P201 enter the external expression benchmark.
    matrix = root/"measured"
    output = matrix/"five-classes.ioe"
    with output.open("w") as dest:
        for n, kind in enumerate(EVENT_TYPES):
            with (root/"original-full"/f"events_{kind}_strict.ioe").open() as src:
                h = src.readline()
                if n == 0:
                    dest.write(h)
                for row in src:
                    dest.write(row)


def original(root):
    runner = Path.home()/".local/opt/omicsmatic/suppa2/2.3"
    matrix = root/"measured"
    for profile in ["exact","ensembl-stable"]:
        out = matrix/("direct-"+profile)
        out.mkdir(exist_ok=True)
        subprocess.run([runner/"bin/python",runner/"suppa.py","psiPerEvent","-e",matrix/(profile+".tsv"),
            "-i",matrix/"five-classes.ioe","-o",out/"events","-s","-m","CRITICAL"],check=True)


def parse_number(x):
    return float("nan") if x=="NA" else float(x)


def read_product(path):
    iterator = rows(path)
    header = next(iterator)
    assert header == list(SAMPLES), (path, header)
    table = {}
    for id_, *r in iterator:
        assert len(r)==2 and id_ not in table
        table[id_] = [parse_number(s) for s in r]
    return table


def inspect(root,profile):
    matrix = root/"measured"
    itr = rows(matrix/(profile+".tsv"))
    assert list(SAMPLES)==next(itr)
    tx = {r[0]:list(map(float,r[1:])) for r in itr}
    measured = [read_product(matrix/("direct-"+profile)/("events."+extension)) for extension in ("psi","tpm")]
    counts = {k:Counter() for k in EVENT_TYPES}
    absent = set()
    all_tx = set()
    max_error = [0.,0.]
    focal = None
    for record in list(rows(matrix/"five-classes.ioe"))[1:]:
        chrom,gene,id_,inc,total = record
        kind = id_.split(";")[1].split(":")[0]
        include = inc.split(",")
        pool = total.split(",")
        all_tx.update(pool)
        miss = {transcript for transcript in pool if transcript not in tx}
        absent.update(miss)
        stat=counts[kind]
        stat["events"]+=1
        if miss:
            stat["events_missing_transcript"]+=1
        else:
            stat["events_with_all_transcripts"]+=1
        for j in range(2):
            denom = sum(tx[x][j] for x in pool) if not miss else math.nan
            psi = sum(tx[x][j] for x in include)/denom if not miss and denom>0 else math.nan
            if not miss and denom==0:
                stat["zero_denominator_cells"]+=1
            if math.isfinite(psi):
                stat["finite_psi_cells"]+=1
            for i,expected in enumerate([psi,denom]):
                observed = measured[i][id_][j]
                assert math.isnan(expected)==math.isnan(observed),(id_,expected,observed)
                if math.isfinite(expected):
                    error=abs(expected-observed)
                    max_error[i]=max(max_error[i],error)
                    assert error<1e-9*max(1.,abs(expected)),(id_,expected,observed)
        if id_==DNM3:
            focal=dict(id=id_,inclusion=include,total=sorted(pool),missing=sorted(miss),
                       finite_psi=sum(math.isfinite(v) for v in measured[0][id_]))
    assert len(measured[0])==len(measured[1])==sum(c["events"] for c in counts.values())
    return dict(class_counts=counts,unique_denominator_transcripts=len(all_tx),
                missing_unique_transcripts=len(absent),matched_unique_transcripts=len(all_tx)-len(absent),
                missing_transcripts_sha256=hashlib.sha256(("\n".join(sorted(absent))+"\n").encode()).hexdigest(),
                focal_event=focal,maximum_absolute_error={"psi":max_error[0],"event_tpm":max_error[1]})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    args=p.parse_args()
    root=args.root.resolve()
    prepare(root)
    annotation(root)
    original(root)
    result=dict(status="PASS",scope="Independent public GEUVADIS LCL expression on five Ensembl release 110 event classes. The 115 P201 whole-blood TPMs were unavailable.",
                **json.loads((root/"measured/inputs.json").read_text()), source_release="SUPPA2 2.3",
                controls={profile:inspect(root,profile) for profile in ["exact","ensembl-stable"]})
    (root/"STUDY-MEASURED.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
