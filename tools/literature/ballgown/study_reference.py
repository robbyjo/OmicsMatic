"""Build and verify the pooled reference-RNA benchmark bundle independently of the P223 participant study."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import zipfile

def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workshop",type=Path,required=True)
    cli.add_argument("--protocol",type=Path,required=True)
    cli.add_argument("--reference-tools",type=Path,required=True,help="Directory containing tools/literature/biobambam2/capture_references.py")
    cli.add_argument("--destination",default="gs://fhs-data/joehanes/omicsmatic/references/ballgown/griffith-cbw-2024")
    cli.add_argument("--out",type=Path,required=True)
    a=cli.parse_args()
    sys.path.insert(0,str(a.reference_tools.resolve()))
    from capture_references import pin
    source=json.loads((a.workshop/"acquisition.json").read_bytes())
    if source["bytes"]!=3348811490 or source["sha256"]!="b3134cf8d1165d6ec04413af6b984f96c326ae1b48f4c16bdc60b3c6889430c4" or len(source["files"])!=36:
        raise ValueError("Incorrect workshop release or incomplete benchmark extraction")
    names={row["file"]:row for row in source["files"]}
    files={n:(a.workshop/n).read_bytes() for n in names}
    for n,b in files.items():
        if len(b)!=names[n]["bytes"] or sha(b)!=names[n]["sha256"]:
            raise ValueError("Changed reference archive member: "+n)
    files["acquisition.json"]=(a.workshop/"acquisition.json").read_bytes()
    files["workshop-2024.md"]=a.protocol.read_bytes()
    bundle=a.out.parent/"cbw2024-reference-rna-ballgown.zip"
    with zipfile.ZipFile(bundle,"x",zipfile.ZIP_DEFLATED,compresslevel=6) as of:
        for name,data in sorted(files.items()):
            info=zipfile.ZipInfo(name,date_time=(1980,1,1,0,0,0))
            info.compress_type=zipfile.ZIP_DEFLATED
            info.external_attr=0o100644<<16
            of.writestr(info,data,compresslevel=6)
    ref=pin(bundle,a.destination.rstrip("/")+"/"+bundle.name)
    record=dict(status="PASS",scope="Already published Universal Human Reference and Human Brain Reference RNA benchmark; six libraries, 30 measurement ctab files and six saved statistical outputs.",
                source_archive={k:v for k,v in source.items() if k!="files"},
                member_sources=source["files"],workspace_bundle_members=len(files),reference=ref,
                analysis_source=dict(commit="339c41348daacda886cbcf97b0181fb449a8d3da",
                                     url="https://raw.githubusercontent.com/griffithlab/rnabio.org/339c41348daacda886cbcf97b0181fb449a8d3da/_posts/0003-03-01-Differential_Expression-Ballgown.md",
                                     bytes=len(files["workshop-2024.md"]),sha256=sha(files["workshop-2024.md"])),
                extraction="Unzip into a new directory; confirm each file's size and SHA256 against member_sources before running study_direct.R.")
    with a.out.open("x") as f:json.dump(record,f,indent=2);f.write("\n")
if __name__=="__main__":main()
