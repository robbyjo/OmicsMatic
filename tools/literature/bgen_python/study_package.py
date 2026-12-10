"""Check measured native scores, three original writer releases and the original July Zarr conversion."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

from study_validate import validate


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["jar","control","original-root","july-source","july-python","library-root","out"]:
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--jar-sha256",required=True)
    a=p.parse_args()
    if sha(a.jar)!=a.jar_sha256:raise ValueError("JAR mismatch")
    a.out.mkdir(parents=True,exist_ok=False)
    java=["java","-jar",a.jar,"bgen-writer"]
    d=a.control
    with (d/"genes.tsv").open() as f:gene_rows=list(csv.DictReader(f,delimiter="\t"))
    cases={}
    for panel,rep in [("beta25","0"),("unweighted","1"),("average","mean")]:
        scores=d/f"scores-{panel}.tsv"
        commands=[("native","1.6.1",java+["impairment","--scores",scores,"--genes",d/"genes.tsv"],"data")]
        for edition in ["1.6.1","1.6.3","1.11.0"]:
            commands.append(("writer-"+edition,edition,java+["impairment-original","--scores",scores,"--genes",d/"genes.tsv",
                    "--python",a.library_root/("v"+edition)/"bin/python","--require-version",edition],"data"))
        july=d/"july"
        flags=["deeprvat-original","--burdens",july/"burdens.zarr","--genes",july/"genes.npy","--samples",july/"sample_ids.zarr",
               "--xy",july,"--metadata",d/"gene-metadata.parquet","--gtf",d/"references/genes.gtf","--source",a.july_source,
               "--python",a.july_python,"--repeat",rep]
        commands.append(("july-zarr","1.6.1",java+flags,"pseudovariants"))
        for route,edition,cmd,basename in commands:
            work=a.out/(panel+"-"+route)
            cp=subprocess.run(list(map(str,cmd+["--out",work])),capture_output=True,text=True)
            if cp.returncode:raise RuntimeError(f"{route} failed with exit {cp.returncode}: {cp.stderr[-1400:]}")
            orig=a.original_root/f"original-july-{edition}"/panel
            bgen=work/(basename+".bgen")
            r=validate(bgen,scores,gene_rows,orig/"data.bgen")
            r["sample_sidecar_byte_identical"]=(work/(basename+".sample")).read_bytes()==(orig/"data.sample").read_bytes()
            assert r["sample_sidecar_byte_identical"]
            if route=="july-zarr":
                c=json.loads((work/"conversion.json").read_text())
                assert c["source_doi"]=="10.5281/zenodo.12742874" and c["versions"]["bgen"]=="1.6.1"
            cases[f"{route}/{panel}"]=r
    a.out.joinpath("comparison.json").write_text(json.dumps({"status":"PASS","package_sha256":a.jar_sha256,"checks":cases},indent=2)+"\n")


if __name__=="__main__":
    main()
