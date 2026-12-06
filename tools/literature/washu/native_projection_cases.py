#!/usr/bin/env python3
"""Select interior head/tail, gapped, oriented windows from original WashU weaver tracks and compare projections."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(2**20), b""):
            digest.update(part)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "nodesource", "frontend", "refs", "out"):
        parser.add_argument("--"+name, required=True, type=Path)
    parser.add_argument("--oracle", type=Path, default=Path(__file__).with_name("native_projection_oracle.cjs"))
    parser.add_argument("--species", nargs="+", default=["rheMac10", "calJac4", "mm10"])
    args = parser.parse_args()
    args.out.mkdir(mode=0o700)
    report = {"jar_sha256": sha(args.jar), "oracle_sha256": sha(args.oracle), "controls": []}
    for species in args.species:
        path = args.refs / ("hg38_"+species+"_axt.gz")
        # A public interval within the FOXP2 region. The paper panel viewport is tested separately.
        locus = "chr7:114100001-114150000"
        raw = subprocess.check_output(["tabix",str(path),locus])
        lines = raw.decode().splitlines()
        if not lines:
            raise ValueError("No genuine source alignments at "+locus)
        plain = args.out / (species+".bed")
        plain.write_bytes(raw)
        candidates = []
        for line in lines:
            chrom,a,b,_ = line.split("\t",3)
            a,b = int(a),int(b)
            if b-a >= 20 and a<114150000 and b>114100000:
                candidates.append((max(114100000,a),min(114150000,b)))
        candidates = [x for x in candidates if x[1]-x[0]>=12]
        a,b = max(candidates,key=lambda x:x[1]-x[0])
        mid = (a+b)//2
        windows = [("rough",locus),("fine","chr7:%s-%s"%(a+2,a+10)),
                   ("fine","chr7:%s-%s"%(mid+1,min(b,mid+167))),("fine","chr7:%s-%s"%(b-4,b))]
        for i,(mode,region) in enumerate(windows):
            output = args.out / (species+"-"+str(i))
            subprocess.run(["java","-XX:ActiveProcessorCount=2","-Xmx2g","-jar",str(args.jar),"washu","align-region",
                            "--genome","hg38","--query-genome",species,"--alignment",str(plain),"--region",region,
                            "--mode",mode,"--out",str(output)],check=True,stdout=subprocess.DEVNULL)
            original = subprocess.check_output([str(args.nodesource),str(args.oracle),str(args.frontend),
                                                str(plain),region,str(output)])
            report["controls"].append({"species":species,"source_file":path.name,"source_window":locus,
                "source_slice_sha256": sha(plain),"region":region,**json.loads(original),
                "alignments_tsv_sha256":sha(output/"alignments.tsv")})
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps([(x["species"],x["source_mode"],x["blocks"]) for x in report["controls"]]))


if __name__=="__main__":
    main()
