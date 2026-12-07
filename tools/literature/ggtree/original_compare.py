"""Compare original ggtree and the packaged command on published taxon data, complete layout layers and saved graphics."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tarfile
from concurrent.futures import ThreadPoolExecutor

def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def run(cmd, log):
    with log.open("wb") as f:
        return subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=300).returncode

def records(path):
    with path.open() as f:
        reader=csv.DictReader(f,delimiter="\t")
        return reader.fieldnames, list(reader)

def prepare(args):
    scripts=Path(__file__).resolve().parent
    source=args.refs/"geiger_2.0.11.tar.gz"
    assert sha(source)=="dcc5a0a988439110078867e0aaf09b048e27db7f02e4cbdfe35783611fde3f69"
    for k in ("primates","geospiza"):
        with tarfile.open(source) as archive:
            (args.work/(k+".rda")).write_bytes(archive.extractfile("geiger/data/"+k+".rda").read())
    inp=args.work/"inputs"
    cmd=[args.rscript,"--vanilla",scripts/"original_figures.R"]
    assert run(cmd+["prepare",args.work,inp],args.work/"prepare.log")==0
    assert sha(args.posterior)=="d5cb8214a8f1165f1dc41edd41dba45aecc6c4b7bd2211d82d2ed2633f628067"
    assert sha(args.beast_jar)=="bd0973b2024a3f3ac4fb3f896900a732f1755b78b1212724360e0cac825f37ac"
    assert run(["java","-Djava.awt.headless=true","-cp",args.beast_jar,"beast.app.treeannotator.TreeAnnotator",
                "-burnin","10","-heights","ca",args.posterior,inp/"annotated.tree"],args.work/"treeannotator.log")==0
    with gzip.open(inp/"finches.nwk.gz","wb") as z:
        z.write((inp/"finches.nwk").read_bytes())
    return cmd,inp

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ("work","refs","rscript","posterior","beast-jar","jar","out"):
        parser.add_argument("--"+n,type=lambda v:Path(v).resolve(),required=True)
    a=parser.parse_args()
    a.work.mkdir()
    direct,inputs=prepare(a)
    cases={
        "primate_default":{"tree":"primates.nwk"},
        "primate_groups":{"tree":"primates.nwk","metadata":"primate-metadata.tsv","tip-label":"species","tip-colour":"genus"},
        "primate_continuous":{"tree":"primates.nex","layout":"circular","metadata":"primate-metadata.tsv",
                             "tip-colour":"log_body_size","right":"true","format":"pdf"},
        "finch_heatmap":{"tree":"finches.nwk","heatmap":"finch-traits.tsv","width":"0.6","offset":"0.1",
                         "right":"true","root-position":"0.12"},
        "finch_fan":{"tree":"finches.nwk","layout":"fan","open-angle":"40","ladderize":"false","branch-length":"none",
                     "metadata":"finch-nodes.tsv","tip-label":"original_name","format":"svg"},
        "finch_slanted":{"tree":"finches.nwk.gz","layout":"slanted","tip-labels":"true"},
        "beast":{"tree":"annotated.tree","tree-format":"beast","tip-labels":"true"}}
    case_log={}
    for name,settings in cases.items():
        d=a.work/("direct-"+name)
        if run(direct+[name,inputs,d],a.work/(name+".original.log")):raise ValueError("Direct "+name)
    def execute(item):
        name,settings=item;d=a.work/("direct-"+name);product=a.work/("packaged-"+name)
        cli=["java","-jar",a.jar,"ggtree","render-original","--rscript",a.rscript]
        for key,v in settings.items():
            cli+=["--"+key,inputs/v if key in {"tree","metadata","heatmap"} else v]
        if "format" not in settings:cli+=["--format","png"]
        cli+=["--out",product]
        if run(cli,a.work/(name+".packaged.log")):raise ValueError("Packaged "+name)
        report=json.loads((product/"original-result.json").read_text())
        result={"direct_exit":0,"packaged_exit":0,"settings":settings,"tips":report["tips"],"nodes":report["nodes"],
                "warnings":report["warnings"],"tables":{}}
        for n in ["nodes.tsv","tree-layers.tsv"]+(["heatmap.tsv"] if name=="finch_heatmap" else []):
            if (d/n).read_bytes()!=(product/n).read_bytes():raise ValueError(name+" "+n+" fields differ")
            fields,entries=records(d/n)
            result["tables"][n]={"rows":len(entries),"fields":fields,"all_fields_byte_identical":True,"sha256":sha(d/n)}
            if n=="tree-layers.tsv":
                result["layers"]={str(i):sum(r["layer"]==i for r in entries) for i in sorted({r["layer"] for r in entries})}
            if n=="heatmap.tsv":
                result["heatmap_observed_entries"]=sum(r["value"]!="NA" for r in entries)
        fmt=settings.get("format","png");fig="tree."+fmt
        v=(d/fig).read_bytes();w=(product/fig).read_bytes()
        result["figure_format"]=fmt
        result["file_byte_identical"]=v==w
        if fmt=="png":
            assert v[:8]==b"\x89PNG\r\n\x1a\n" and v==w
            result["dimensions_px"]=struct.unpack(">II",v[16:24])
            result["all_pixel_data_byte_identical"]=True
        elif fmt=="pdf":
            mask=lambda x:re.sub(rb"(/(?:CreationDate|ModDate) \(D:)\d{14}",rb"\g<1>00000000000000",x)
            assert v.startswith(b"%PDF") and v.rstrip().endswith(b"%%EOF") and mask(v)==mask(w)
            result["all_pdf_bytes_except_creation_and_modification_dates_identical"]=True
        else:
            assert b"<svg" in v and v==w
            result["entire_svg_document_identical"]=True
        result["direct_figure_sha256"]=sha(d/fig)
        result["packaged_figure_sha256"]=sha(product/fig)
        return name,result,report["packages"]
    with ThreadPoolExecutor(3) as ex:
        for name,res,packages in ex.map(execute,cases.items()):
            case_log[name]=res
    # Preserve diagnostics for missing R, ambiguous multiple trees, duplicate keys and malformed input.
    (inputs/"multi.nwk").write_text("(A:1,B:2);\n(A:1,B:2);\n")
    (inputs/"badmeta.tsv").write_text("label\tgroup\nfortis\tA\nfortis\tB\n")
    (inputs/"wrong.nwk").write_text("not-a-phylogenetic-tree")
    diagnostics={}
    commands={"missing_runtime":(["--rscript",a.work/"unavailable-r","--tree",inputs/"finches.nwk"],3),
              "missing_tree":(["--tree",inputs/"missing.nwk"],3),
              "multiple_trees":(["--tree",inputs/"multi.nwk"],2),
              "invalid_phylogeny":(["--tree",inputs/"wrong.nwk"],2),
              "duplicate_annotation_keys":(["--tree",inputs/"finches.nwk","--metadata",inputs/"badmeta.tsv"],2),
              "missing_aesthetic":(["--tree",inputs/"finches.nwk","--tip-colour","missing"],2)}
    for name,(options,expected) in commands.items():
        out=a.work/("negative-"+name)
        common=[] if "--rscript" in options else ["--rscript",a.rscript]
        cmd=["java","-jar",a.jar,"ggtree","render-original",*common,*options,"--out",out]
        rc=run(cmd,a.work/(name+".negative.log"))
        assert rc==expected and (out/"WARNINGS.md").is_file() and not any(out.glob("tree.*"))
        diagnostics[name]={"exit_code":rc,"actionable_warning":True,"figure_published":False}
    a.out.write_text(json.dumps({"status":"PASS","jar_sha256":sha(a.jar),"upstream":"3.2.1",
        "packages":packages,"cases":case_log,"diagnostics":diagnostics},indent=2)+"\n")
if __name__=="__main__":
    main()
