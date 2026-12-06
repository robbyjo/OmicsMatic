"""Run the packaged release on source controls and compare every supported scientific product."""
import argparse
import json
from pathlib import Path
import subprocess
from original_compare import compare,hash_file


def java(jar,runtime,operation,options,out):
    args=["java","-jar",str(jar),"saw",operation,"--runtime-dir",str(runtime),"--threads","8" if operation in ("map-count-original","count-original","register-original") else "4"]
    for k,v in options.items():args+=["--"+k,str(v)]
    args+=["--out",str(out)]
    run=subprocess.run(args,capture_output=True,text=True)
    if run.returncode:raise RuntimeError(operation+" exited "+str(run.returncode)+": "+run.stderr[-1200:])
    return run.returncode


def equivalent_log(a,b):
    def read(p):
        result={}
        for line in p.read_text().splitlines():
            if "|" in line:
                key,val=map(str.strip,line.split("|",1))
                if key in result:raise ValueError("Duplicate STAR field: "+key)
                result[key]=val
        return result
    va,vb=read(a),read(b)
    ignored=["Started job on","Started mapping on","Finished on","Mapping speed, Million of reads per hour"]
    for k in ignored:
        va.pop(k,None);vb.pop(k,None)
    if not va or va!=vb:raise ValueError("Different STAR analytical summary fields")
    return {"scientific_fields":len(va),"all_scientific_fields_equal":True,"excluded_timing_fields":ignored,
            "total_input_reads":int(va["Number of input reads"])}


def run(jar,work,runtime,results,mode):
    work=work.resolve()
    raw=work/"large-direct/C02533C1.raw.gef"
    idx=work/"mouse-reference-ranged/Mus_musculus_index"
    refs=work.parent/"refs/kidney"
    source=work/"lane-direct/results"
    lane=source/"00.mapping"
    called=source/"02.count"
    root="C02533C1.Aligned.sortedByCoord.out.merge.q10.dedup.target.bam"
    cfiles={"annotated.bam":("bam",called/root),"raw.gef":("hdf",called/"C02533C1.raw.gef"),
            "count-summary.tsv":("table",called/(root+".summary.stat")),
            "saturation.tsv":("table",called/"C02533C1_raw_barcode_gene_exp.txt")}
    common={"chip":"C02533C1","annotation":idx/"genes/Mus_musculus.GRCm38.93.saw.gtf"}
    if mode=="map":
        operation="map-count-original"
        opt={**common,"species":"mouse","mask":refs/"C02533C1.barcodeToPos.h5","index":idx/"STAR",
             "read1":refs/"V350195543_L01.first-200000.R1.fq.gz","read2":refs/"V350195543_L01.first-200000.R2.fq.gz"}
        files={**cfiles,"mapped.bam":("bam",lane/"V350195543_L01.Aligned.sortedByCoord.out.bam"),
               "barcode-reads-counts.tsv":("table",lane/"V350195543_L01.barcodeReadsCount.txt"),
               "mapping-summary.txt":("log",lane/"V350195543_L01.Log.final.out"),
               "cid-stats.txt":("table",lane/"V350195543_L01.CIDMap.stat"),
               "CIDCount.txt":("table",lane/"CIDCount")}
    elif mode=="count":
        operation="count-original";opt={**common,"bam":lane/"V350195543_L01.Aligned.sortedByCoord.out.bam"};files=cfiles
    elif mode=="bin":
        operation="bin-original";opt={"input":work/"kidney-block/block.gem","bins":"1,20,50"}
        files={"bins.gef":("hdf",work/"block-direct/C02533C1.raw.gef")}
    elif mode=="segment":
        operation="segment-original"; opt={"image":work/"ssdna-positive/registered.tif"}
        files={"cell-mask.tif":("tiff",work/"ssdna-positive/direct.tif")}
    elif mode=="cells":
        operation="cells-original";opt={"input":raw,"cell-mask":work/"kidney-4096/cell-mask.tif"}
        files={"cellbin.gef":("hdf",work/"large-direct/cellbin.gef"),
               "adjusted.cellbin.gef":("hdf",work/"large-direct/correction/C02533C1.adjusted.cellbin.gef")}
    elif mode in ("tissue-masked","tissue-expression","tissue-dnb"):
        operation="tissue-original"
        opt={"input":raw,"chip":"C02533C1","bins":"1,20,50"}
        stem=mode.split("-")[-1]
        if stem=="dnb":
            opt["input"]=work/"matching-lane-final/raw.gef"
            opt["dnb"]=work/"matching-lane-final/dnb.tsv"
            stem="masked"
        if stem=="masked":opt["tissue-mask"]=work/("matching-lane-final/tissue-mask.tif" if mode=="tissue-dnb" else "kidney-4096/tissue-mask.tif")
        base=work/("matched-dnb-direct" if mode=="tissue-dnb" else f"tissue-{stem}-without-dnb")
        files={"tissue.gef":("hdf",base/"C02533C1.tissue.gef"),"tissuecut.stat":("table",base/"tissuecut.stat"),
               "tissue-bins.gef":("hdf",work/"verified-tissue-bins"/(mode.removeprefix("tissue-")+".gef"))}
        if stem=="expression":files["detected-tissue-mask.tif"]=("tiff",base/"bin1_img_tissue_cut.tif")
    else:raise ValueError("Unknown scientific mode")
    rootout=results/mode
    rootout.parent.mkdir(exist_ok=True,parents=True)
    identity=hash_file(jar)
    java(jar,runtime,operation,opt,rootout)
    if identity!=hash_file(jar):raise ValueError("Package changed during original qualification")
    report=json.loads((rootout/"original-result.json").read_text())
    if operation!=report["operation"] or report["release"]!="7.0.1" or not all(v["exit"]==0 for v in report["stages"].values()):
        raise ValueError("Worker did not successfully complete all reported original stages")
    differences={}
    for filename,(kind,path) in files.items():
        actual=rootout/filename
        if hash_file(actual)!=report["products"][filename]["sha256"]:raise ValueError("Different product identity: "+filename)
        differences[filename]=equivalent_log(path,actual) if kind=="log" else compare(kind,path,actual)
    result={"status":"PASS","case":mode,"operation":operation,"jar_sha256":identity,
            "direct_exit":0,"packaged_exit":0,"image_manifest_sha256":report["image_manifest_sha256"],
            "original_stages":report["stages"],"warnings":report["warnings"],"products":differences}
    with (results/(mode+".json")).open("x") as output:
        json.dump(result,output,indent=2)
        output.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","runtime","work","results"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--mode",choices=["map","count","bin","cells","segment","tissue-masked","tissue-expression","tissue-dnb"],required=True)
    run(**vars(p.parse_args()))
