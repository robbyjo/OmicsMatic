"""Archive public records and aggregate inputs for the P239 comparison."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

from p239_prepare import BOOKS, FINN, VCF, check_generations, query, table

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/mendelianrandomization/P239-v1"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def archive(path, source):
    size = path.stat().st_size
    sha = digest(path)
    uri = f"{PREFIX}/{sha[:16]}/{path.name}"
    subprocess.run(["gcloud","storage","cp","--no-clobber",str(path),uri],check=True)
    info = json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    generation = str(info["generation"])
    versioned = uri+"#"+generation
    with subprocess.Popen(["gcloud","storage","cat",versioned],stdout=subprocess.PIPE) as proc:
        restored = hashlib.file_digest(proc.stdout,"sha256").hexdigest()
        if proc.wait() != 0:
            raise ValueError("GCS readback failed for "+versioned)
    if int(info["size"]) != size or sha != restored:
        raise ValueError("GCS restored bytes differ for "+versioned)
    return dict(name=path.name,source=source,bytes=size,sha256=sha,uri=uri,generation=generation,
                gcs_crc32c=info["crc32c_hash"],full_generation_readback=True,restore=["gcloud","storage","cp",versioned,path.name])

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for n in ("inputs","panel","out"):
        parser.add_argument("--"+n,type=Path,required=True)
    args = parser.parse_args()
    args.out.mkdir()
    files = []
    for name,(url,expected) in BOOKS.items():
        p = args.inputs/name
        if digest(p) != expected:
            raise ValueError("Unexpected workbook digest for "+name)
        files.append((p,url))
    candidates = [r for r in table(args.panel/"candidates.tsv") if r["passes"] == "TRUE"]
    regions = [f"{r['chrom']}:{r['pos']}-{r['pos']}" for r in candidates]
    check_generations()
    original = query((args.panel/"index-cache").resolve(),"-h",FINN,*regions)
    check_generations()
    finn = args.out/"FinnGen-R12-NAFLD-selected.tsv"
    finn.write_text(original)
    files.append((finn,FINN+"#1729594049383918"))
    files.append((args.panel/"signed-ld.tsv",VCF+" (503 Phase 3 EUR participants, effect-allele dosage correlation)"))
    files.append((args.panel/"instruments.tsv","Aligned deCODE Table 2 and publicly released FinnGen R12 variant effects"))
    result = {"members":[archive(p,u) for p,u in files],"complete_exact_generation_readback":True,
              "scope":"Public workbooks and aggregate variant reference inputs"}
    (args.out/"P239-REFERENCES.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
