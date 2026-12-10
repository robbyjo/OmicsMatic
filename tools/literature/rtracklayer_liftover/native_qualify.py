"""Exercise GRanges block projection on full GENCODE v19 gene spans and controlled alignments."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
from pathlib import Path

GENCODE = "9909e8123a40eca090c3f8e501633f7cc65cd6c4adb83b95009745eca3564d70"
CHAIN = "5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d"
COLUMNS = "id chrom start end strand label".split()


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def writer(stream):
    return csv.writer(stream, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)


def invoke(cmd, log, code=0):
    with log.open("w") as stream:
        result = subprocess.run([str(t) for t in cmd],stdout=stream,stderr=subprocess.STDOUT)
    if result.returncode != code:
        raise RuntimeError(f"{cmd[0]} exited {result.returncode}, expected {code}: {log.read_text()[-1500:]}")


def prepare(a):
    root = a.work.resolve()
    root.mkdir()
    assert digest(a.gtf) == GENCODE and digest(a.chain) == CHAIN
    chain = root/"human.chain"
    chain.write_bytes(gzip.decompress(a.chain.read_bytes()))
    genes, exons = root/"genes.tsv", root/"exons.tsv"
    with genes.open("w") as gs, exons.open("w") as ex, gzip.open(a.gtf,"rt") as source:
        g, e = writer(gs), writer(ex)
        header = COLUMNS[:5] + ["gene_name","gene_type","source"]
        for out in (g,e):
            out.writerow(header)
        for row in csv.reader((line for line in source if not line.startswith("#")),delimiter="\t"):
            if row[2] != "gene" and (row[0] != "chr22" or row[2] != "exon"):
                continue
            attrs = dict(re.findall(r'([A-Za-z0-9_]+) "([^"]*)"', row[8]))
            feature = attrs.get("exon_id", attrs["gene_id"]) if row[2]=="exon" else attrs["gene_id"]
            out = g if row[2]=="gene" else e
            out.writerow([feature,row[0],row[3],row[4],row[6],attrs["gene_name"],attrs["gene_type"],row[1]])
    synth = root/"control.chain"
    entries = [("x",100,"+",3,12,"A",40,"+",0,9,"9"),
               ("x",100,"+",0,18,"B",50,"-",1,19,"18"),
               ("x",100,"+",0,18,"C",29,"+",0,18,"18"),
               ("x",100,"+",1,18,"B_alt",40,"+",12,29,"17"),
               ("y",50,"-",0,11,"D",80,"+",12,24,"3 2 3\n6"),
               ("y",50,"-",0,11,"E",70,"-",12,22,"3 2 1\n6"),
               ("y_alt",80,"+",1,17,"F",100,"+",25,41,"16"),
               ("z",20,"+",1,6,"alt_filter",20,"+",2,7,"5")]
    with synth.open("w") as out:
        for i,(fr,fs,fd,fl,fh,to,ts,td,tl,th,blocks) in enumerate(entries,1):
            out.write(f"chain {i*17} {fr} {fs} {fd} {fl} {fh} {to} {ts} {td} {tl} {th} {i}\n{blocks}\n\n")
    def query(name,rows):
        path = root/(name+".tsv")
        with path.open("w") as out:
            w=writer(out); w.writerow(COLUMNS); w.writerows(rows)
        return path
    short = query("short",[("dup","x",5,5,"+","NA"),("dup","y",40,50,"-","space label")])
    repeated = query("equal-repeated",[("", "x",5,5,"*",s) for s in ("","NA","0")])
    # Irregular input order and half-open gaps exercise both search directions and empty IRanges.
    sparse = query("sparse",[(f"v{i%4}",chrom,s,t,strand,f"row {i}") for i,(chrom,s,t,strand) in
              enumerate((chrom,s,t,strand) for j in range(11) for chrom in ("y","unplaced","x","y_alt","z")
                        for s in (j+1,40+j) for t in (s-1,s,s+3) for strand in ("+","-","*"))])
    empty = query("empty",[])
    absent = query("absent",[("no","missing",7,9,"*","")])
    cases=[("gencode-all-genes",genes,chain,"_"),("gencode-chr22-exons",exons,chain,"_"),
           ("few",short,synth,"_"),("equal",repeated,synth,"_"),("dense",sparse,synth,"_"),
           ("all-contigs",sparse,synth,"none"),("literal-filter",sparse,synth,"B"),("empty",empty,synth,"_"),
           ("unchained",absent,synth,"_")]
    design = root/"cases.tsv"
    with design.open("w") as out:
        w=writer(out); w.writerow(["case","input","chain","exclude"]); w.writerows(cases)
    for version, r in [("1.62.0",a.historical),("1.72.0",a.current)]:
        gold=root/version
        invoke([r,"--vanilla",a.rscript,design,gold],root/(version+".log"))
        assert (gold/"versions.txt").read_text().splitlines()[0] == version


def table(path):
    with path.open() as stream:
        yield from csv.DictReader(stream,delimiter="\t")


def compare(a):
    w=a.work.resolve()
    a.out.mkdir()
    results={}
    for d in table(w/"cases.tsv"):
        label=d["case"]
        out=a.out/label
        # The whole-human input also exercises transparent gzip chain reading.
        chain_arg=a.chain if label.startswith("gencode") else d["chain"]
        invoke(["java","-jar",a.jar,"liftover-r","ranges","--chain",chain_arg,"--input",d["input"],
                "--exclude",d["exclude"],"--out",out],a.out/(label+".log"))
        hashes={f:digest(out/f) for f in ("ranges.tsv","counts.tsv")}
        for version in ("1.62.0","1.72.0"):
            for f,expected in hashes.items():
                assert digest(w/version/label/f)==expected, (label,f,version)
        ns=[int(r["mappings"]) for r in table(out/"counts.tsv")]
        nr=sum(ns)
        empty_width=sum(int(r["start"])==int(r["end"])+1 for r in table(out/"ranges.tsv"))
        results[label]=dict(input_ranges=len(ns),mapped_inputs=sum(k>0 for k in ns),zero_hit_inputs=ns.count(0),
                           multiple_hit_inputs=sum(k>1 for k in ns),mapped_block_ranges=nr,width_zero_pieces=empty_width,
                           exact_order_strand_coordinates_ids_and_metadata=True, table_sha256=hashes)
    assert results["gencode-all-genes"]["input_ranges"]>50000 and results["gencode-all-genes"]["multiple_hit_inputs"]>1000
    assert results["gencode-chr22-exons"]["input_ranges"]>10000 and results["dense"]["width_zero_pieces"]>0
    assert results["empty"]["input_ranges"]==0 and results["unchained"]["zero_hit_inputs"]==1
    versions={v:(w/v/"versions.txt").read_text().splitlines() for v in ("1.62.0","1.72.0")}
    record=dict(status="PASS",jar_sha256=digest(a.jar),original_runtimes=versions,
                gencode_release=19,gencode_gtf_sha256=GENCODE,ucsc_hg19_to_hg38_chain_sha256=CHAIN,cases=results)
    (a.out/"NATIVE-QUALIFICATION.json").write_text(json.dumps(record,indent=2)+"\n")
    print("PASS",len(results),"cases",sum(v["input_ranges"] for v in results.values()),"inputs",
          sum(v["mapped_block_ranges"] for v in results.values()),"block pieces per authentic R edition")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["prepare","compare"])
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--chain",type=Path,required=True)
    p.add_argument("--gtf",type=Path)
    p.add_argument("--rscript",type=Path,default=Path(__file__).with_name("native_reference.R"))
    p.add_argument("--historical",type=Path)
    p.add_argument("--current",type=Path)
    p.add_argument("--jar",type=Path)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    (prepare if a.action=="prepare" else compare)(a)
