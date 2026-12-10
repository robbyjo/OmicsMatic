"""Archive P023 reconstruction references with complete generation-specific SHA-256 readback."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from biobambam2.capture_references import pin, digest


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--prefix",required=True)
    parser.add_argument("--group",choices=["genome-and-tools","jurkat"],required=True)
    args=parser.parse_args()
    root=args.root
    inputs=json.loads((root/"inputs/inputs.json").read_bytes())
    if inputs["status"]!="PASS" or not args.prefix.startswith("gs://"):
        raise ValueError("Verify the source set and supply the GCS reference prefix")
    files={r["file"]:(root/"inputs"/r["file"],r) for r in inputs["source_files"]}
    cut=json.loads((root/"cutadapt-1.18/runtime.json").read_bytes())
    if cut["status"]!="PASS":
        raise ValueError("Complete historical Cutadapt restoration first")
    for r in cut["locked"]:
        files[r["file"]]=(root/"cutadapt-1.18"/r["file"],r)
    results=[]
    for name,(source,record) in files.items():
        if name.endswith(".sra")!=(args.group=="jurkat"):
            continue
        if source.stat().st_size!=record["bytes"] or digest(source)!=record["sha256"]:
            raise ValueError("Changed verified source "+name)
        results.append(dict(pin(source,args.prefix.rstrip("/")+"/"+args.group+"/"+name),source=record.get("url",record.get("source"))))
    manifest={"status":"PASS","references":results,"group":args.group}
    if args.group=="genome-and-tools":
        manifest.update(index_members=inputs["index_members"],index_sequences=inputs["sequences"],
                        total_reference_bp=inputs["total_reference_bp"],upstream_index_provenance=inputs["upstream_index_provenance"],
                        metadata_only_haplotypes=inputs["metadata_only_haplotypes"])
    target=root/(args.group+"-references.json")
    tmp=target.with_suffix(".tmp");tmp.write_text(json.dumps(manifest,indent=2)+"\n");tmp.replace(target)


if __name__=="__main__":
    main()
