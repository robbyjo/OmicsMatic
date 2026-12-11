"""Check native BCL demultiplexing on public MiSeq calls, explicit cycle masks and three NextSeq-style tiles."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tarfile
import xml.etree.ElementTree as ET

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from nextseq_lane_benchmark import LENGTHS, TILES, SOURCE_DIR, write_cycle

FLOWCELL = "f1f91cf58bbc67d22a30a2057dc6c86a681b21e9ce8cc49789e4cea031862330"
SHEET = "4d483f493e140b588bbbbc81ede2999e8c73b9655e304733b17e3a150ee2a06e"
SNAPS = {
    "4.0.3":("bb0fc446bbf417c1fc48e5663e06cbb4e5e42b34","88774cdf06a076abae1ff893a3016a68ac43c2bdbebed080aa0038fd49adbe33"),
    "4.2.7":("29eb51e782b783b91f62302876c3b1d9dc336885","7dddc19f98b99cf616f1117afd641216b6d43a2842b14c0451ba5e82efb174e5"),
    "4.3.6":("54cd970e633efbd6adab9fc5610dd280e50ab32c","93387fab6cc599acd02522cf434eb50d143c0c4b98ccfc8628e10473fd56156d"),
    "4.3.13":("27cceb2eb8aa959d4a8819caab886386a59a3789","342af7b91c43a4636505e68cd144a2754d161f1110fc23be7d10b542fa968ec1"),
}
MASK = "N2Y28N1;N2I3N2;N1I3N2;N1Y63N2"
INDEXES = {"ControlA":("AAA","CCC"), "ControlB":("TTT","GGG")}
COMPLEMENT = str.maketrans("ACGTN","TGCAN")
NAME = {"ControlA":"ControlA_S1", "ControlB":"ControlB_S2","Undetermined":"Undetermined_S0","Sample1":"Sample1_S1"}


def digest(path, algorithm="sha256", opener=open):
    with opener(path,"rb") as handle:
        return hashlib.file_digest(handle,algorithm).hexdigest()


def cases():
    return {"native-miseq":("original",False,None,None),
            "native-masked-per-tile":("masked",True,(1,0),None),
            "native-masked-lane":("lane",True,(1,0),None),
            "native-reversed-tolerances":("lane",True,(0,1),None),
            "native-middle-tile":("lane",True,(1,0),1102)}


def prepare(source, work):
    archive=source/"flowcell.tar.gz"
    assert digest(archive)==FLOWCELL and digest(source/"flowcell_samplesheet.csv")==SHEET
    work.mkdir(parents=True,exist_ok=False)
    root=work/"original"
    root.mkdir()
    with tarfile.open(archive) as tf:
        for member in tf:
            parts=Path(member.name).parts
            if not member.isfile() or len(parts)<2 or parts[0]!=SOURCE_DIR or any(p.startswith(".") for p in parts):
                continue
            target=root.joinpath(*parts[1:])
            target.parent.mkdir(exist_ok=True,parents=True)
            with tf.extractfile(member) as src,target.open("xb") as dest: shutil.copyfileobj(src,dest)
    run=ET.parse(root/"RunInfo.xml")
    node=run.find("./Run/Reads")
    for child in list(node):node.remove(child)
    for i,(n,flag) in enumerate([(31,"N"),(7,"Y"),(6,"Y"),(66,"N")],1):
        ET.SubElement(node,"Read",Number=str(i),NumCycles=str(n),IsIndexedRead=flag)
    masked=work/"masked"
    masked.mkdir()
    # Hardlinked cycle/position/filter bytes are never modified. Only the technical RunInfo is new.
    import os
    shutil.copytree(root/"Data",masked/"Data",copy_function=os.link)
    run.write(masked/"RunInfo.xml",encoding="UTF-8")
    aggregate=work/"lane"
    lane=aggregate/"Data/Intensities/BaseCalls/L001"
    lane.mkdir(parents=True)
    coords=aggregate/"Data/Intensities/L001"
    coords.mkdir()
    run.find("./Run/FlowcellLayout").attrib.update(SurfaceCount="1",SwathCount="1",TileCount="3")
    run.write(aggregate/"RunInfo.xml",encoding="UTF-8")
    src=root/"Data/Intensities/BaseCalls/L001"
    for c in range(1,111): write_cycle(lane/f"{c:04d}.bcl.bgzf",(src/f"C{c}.1/s_1_1101.bcl").read_bytes())
    (lane/"s_1.bci").write_bytes(b"".join(struct.pack("<II",t,n) for t,n in zip(TILES,LENGTHS)))
    shutil.copyfile(src/"s_1_1101.filter", lane/"s_1.filter")
    shutil.copyfile(root/"Data/Intensities/L001/s_1_1101.locs",coords/"s_1.locs")
    for m1,m2 in [(0,1),(1,0)]:
        text=(f"[Header]\nFileFormatVersion,2\n[BCLConvert_Settings]\nOverrideCycles,{MASK}\n"
              f"BarcodeMismatchesIndex1,{m1}\nBarcodeMismatchesIndex2,{m2}\n[BCLConvert_Data]\nLane,Sample_ID,index,index2\n")
        (work/f"{m1}-{m2}.csv").write_text(text+"1,ControlA,AAA,CCC\n1,ControlB,TTT,GGG\n",encoding="utf-8")


def run_java(source,work,java,jar):
    for name,(layout,masked,m,only_tile) in cases().items():
        csv=work/f"{m[0]}-{m[1]}.csv" if masked else source/"flowcell_samplesheet.csv"
        command=[java,"-jar",str(jar),"bcl-convert","demultiplex","--run-folder",str(work/layout),"--sample-sheet",str(csv),
                 "--out",str(work/name),"--no-config","--no-log"]
        if masked: command.extend(["--i5-orientation","reverse-complement"])
        if only_tile or layout!="lane": command.extend(["--tiles",str(only_tile or 1101)])
        with (work/(name+".log")).open("xb") as out: subprocess.run(command,stdout=out,stderr=subprocess.STDOUT,check=True)


def oracle(root):
    lane=root/"Data/Intensities/BaseCalls/L001"
    pf=(lane/"s_1_1101.filter").read_bytes()[12:]
    coords=(root/"Data/Intensities/L001/s_1_1101.locs").read_bytes()[12:]
    calls=[(lane/f"C{i}.1/s_1_1101.bcl").read_bytes()[4:] for i in range(1,111)]
    assert all(len(c)==len(pf) for c in calls) and len(coords)==8*len(pf)
    masks={name:{} for name in cases()}
    totals={name:Counter() for name in cases()}
    seq=bytes([ord("N") if c==0 else b"ACGT"[c&3] for c in range(256)])
    qual=bytes([35 if c==0 else 33+(c>>2) for c in range(256)])
    prefix=b"@M11111:222:000000000-K9H97:1:"
    source_md5=hashlib.md5()
    for i,(passed,raw,(x,y)) in enumerate(zip(pf,zip(*calls),struct.iter_unpack("<ff",coords),strict=True)):
        if not passed: continue
        c=bytes(raw)
        bases=c.translate(seq)
        qualities=c.translate(qual)
        xy=f":{math.floor(1000+10*x+0.5)}:{math.floor(1000+10*y+0.5)} ".encode()
        h=prefix+b"1101"+xy+b"1:N:0:1\n"+bases+b"\n+\n"+qualities+b"\n"
        source_md5.update(h)
        masks["native-miseq"].setdefault(("Sample1",1),hashlib.sha256()).update(h)
        totals["native-miseq"]["Sample1"]+=1
        # Original physical cycles numbered from zero: template [0,31), indexes [31,38) and [38,44), template [44,110).
        a=bases[33:36].decode(); b=bases[39:42].decode()
        i5=b.translate(COMPLEMENT)[::-1]
        dists={k:(sum(i!=j for i,j in zip(a,p)),sum(i!=j for i,j in zip(i5,q))) for k,(p,q) in INDEXES.items()}
        tile=TILES[0] if i<LENGTHS[0] else TILES[1] if i<sum(LENGTHS[:2]) else TILES[2]
        read_parts=[bases[2:30]+b"\n+\n"+qualities[2:30]+b"\n",bases[45:108]+b"\n+\n"+qualities[45:108]+b"\n"]
        for name,(layout,masked,mm,only_tile) in cases().items():
            if not masked or only_tile and tile!=only_tile: continue
            ids=[k for k,(d1,d2) in dists.items() if d1<=mm[0] and d2<=mm[1]]
            assert len(ids)<=1
            sample=ids[0] if ids else "Undetermined"
            totals[name][sample]+=1
            start=prefix+str(tile if layout=="lane" else 1101).encode()+xy
            for j,data in enumerate(read_parts,1):
                header=start+f"{j}:N:0:{a}+{b}\n".encode()
                masks[name].setdefault((sample,j),hashlib.sha256()).update(header+data)
    return masks,totals,source_md5.hexdigest()


def verify(source,work,jar):
    expected,counts,md5=oracle(work/"original")
    results={}
    for name, hashes in expected.items():
        output=work/name/"results"
        got={}
        for (sample,read),h in hashes.items():
            file=output/f"{NAME[sample]}_L001_R{read}_001.fastq.gz"
            actual=digest(file,opener=gzip.open)
            assert actual==h.hexdigest(),(name,file)
            got[file.name]=actual
        assert set(got)=={f.name for f in output.glob("*.fastq.gz")}
        with (output/"samples.tsv").open() as f: yields={r["sample_id"]:int(r["passing_clusters"]) for r in csv.DictReader(f,delimiter="\t")}
        assert all(counts[name][k]==v for k,v in yields.items())
        results[name]={"samples":dict(counts[name]),"pass_filter":sum(counts[name].values()),"uncompressed_fastq_sha256":got}
    assert all(results[n]["pass_filter"]==617038 for n in results if n!="native-middle-tile")
    assert results["native-middle-tile"]["pass_filter"]==193903
    assert counts["native-reversed-tolerances"]!=counts["native-masked-lane"]
    fastq=work/"native-miseq/results/Sample1_S1_L001_R1_001.fastq.gz"
    assert digest(fastq,"md5",gzip.open)==md5=="0675fb6365322eaafb33c0f8e862b54b"
    snapshots={}
    for version,(commit,pin) in SNAPS.items():
        file=source/"vendor-snapshots"/("bclconvert-"+version+".snap.json")
        assert digest(file)==pin
        case=json.loads(file.read_bytes())["homo sapiens illumina [bcl]"]
        target=fastq.name+":md5,"
        values=json.dumps(case["content"])
        import re
        matches=re.findall(re.escape(target)+r"([0-9a-f]{32})",values)
        assert len(matches)==1, (version,matches)
        assert (matches[0]==md5)==(version!="4.0.3")
        snapshots[version]={"commit":commit,"snapshot_sha256":pin,"published_md5":matches[0],"matches_native_uncompressed_md5":matches[0]==md5}
    return {"status":"PASS","jar_sha256":digest(jar),"original_archive_sha256":FLOWCELL,"original_sheet_sha256":SHEET,
            "actual_miseq_raw_clusters":sum(LENGTHS),"actual_miseq_passing_clusters":617038,"native_uncompressed_md5":md5,
            "vendor_comparisons":snapshots,"independent_reference":"Original BCL bytes, PF bytes and LOCS decoded independently in Python",
            "full_record_comparisons":results,"sample_index_scope":"Constructed comparative read layouts label genomic cycles as technical indexes; sample labels are controls.",
            "picard_scope":"Earlier public NextSeq lane qualification agreed on all 617,038 sequences, qualities and order with Picard 3.4.0; no new Picard execution in this validation.",
            "historical_study_vendor_runs":"skipped","historical_vendor_editions_qualified":False}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation",choices=["prepare","run","verify"])
    parser.add_argument("--source",required=True,type=Path)
    parser.add_argument("--work",required=True,type=Path)
    parser.add_argument("--java",default="java")
    parser.add_argument("--jar",type=Path)
    args=parser.parse_args()
    if args.operation=="prepare":prepare(args.source,args.work)
    elif args.operation=="run":run_java(args.source,args.work,args.java,args.jar)
    else:
        receipt=verify(args.source,args.work,args.jar)
        with (args.work/"qualified.json").open("x",encoding="utf-8") as f:json.dump(receipt,f,indent=2);f.write("\n")
