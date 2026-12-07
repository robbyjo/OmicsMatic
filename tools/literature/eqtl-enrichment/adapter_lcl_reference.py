"""Preserve the published GM12878 annotation release at an exact Cloud Storage generation."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile
from adapter_lcl_inputs import PRED,digest

URI="gs://fhs-data/joehanes/omicsmatic/references/eqtl-enrichment/gm12878-lcl/pairs.E2G.scE2G_multiome.res.tsv.gz"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--file",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    o=p.parse_args()
    sha=digest(o.file)
    cli=["gcloud","--quiet","storage"]
    describe=cli+["objects","describe",URI,"--format=json"]
    stat=subprocess.run(describe,capture_output=True)
    if stat.returncode:
        subprocess.run(cli+["cp","--if-generation-match=0",str(o.file),URI],check=True)
        stat=subprocess.run(describe,capture_output=True,check=True)
    meta=json.loads(stat.stdout)
    gen=str(meta["generation"])
    src=URI+"#"+gen
    with tempfile.TemporaryDirectory(dir=o.file.parent) as tmp:
        back=Path(tmp)/"verify.gz"
        subprocess.run(cli+["cp",src,str(back)],check=True)
        assert back.stat().st_size==o.file.stat().st_size and digest(back)==sha
    o.out.write_text(json.dumps(dict(status="PASS",source=PRED,uri=URI,generation=gen,bytes=o.file.stat().st_size,sha256=sha,
        full_generation_readback=True,restore=["gcloud","storage","cp",src,o.file.name]),indent=2)+"\n")


if __name__=="__main__":
    main()
