"""Compare the packaged command against the authors' original R functions on synthetic duos."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

REV = "c10f6e540d2db85c3a72247c2c722e052b6f6c55"
PINS = {
    "duoNovo.R": "d04296dafa547da0ebfce3532c45dd4fe75347d2fec4521b654c8727ecfed576",
    "getHaplotypes.R": "2584f2894cffa07a7be730b796ee1492a83f2828fe1fc4ed5cd2a0f1c1a1791c",
    "getHaplotypeBlockCoordinates.R": "1ef254bd0c2f4d7a77244a65fd42d18d9a5c5f50013102d30b3b101f10694c82",
    "classifyVariants.R": "eff6eeccdca190f021df78e88aa7d089c5989a0665d4250166ec99de16a7ba05",
}
SCRIPT = r"""
suppressPackageStartupMessages(library(VariantAnnotation))
suppressPackageStartupMessages(library(matrixStats))
for (f in list.files("R", pattern="[.]R$",full.names=TRUE)) source(f)
check <- function(name,file="family.vcf",...) {
  z <- duoNovo(file,proband_column_identifier="Child",...)
  z <- as.data.frame(z)
  fields <- z[, c("start","end","phasing1","phasing2","depth1","depth2","GQ1","GQ2","tested_allele",
      "duoNovo_classification","QC_fail_step","IBD_hamming_distance","non_IBD_hamming_distance",
      "supporting_counts_het_hom","supporting_counts_het_het","supporting_counts_hom_het",
      "n_de_novo_same_orientation_same_PS")]
  names(fields)[3:8] <- c("phasing_proband","phasing_parent","depth_proband","depth_parent",
      "GQ_proband","GQ_parent")
  write.table(fields,paste0(name,".tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
check("default")
check("both",test_reference_allele=TRUE)
check("target",candidate_variant_coordinates=c("chr1:1-999999","chr1:1000001-1025150"),
      test_reference_allele=TRUE,IBD_distance_cutoff=1,non_IBD_distance_cutoff=39,
      problematic_regions="exclude.bed")
check("depth_only",file="depth.vcf")
"""

def fixture(path):
    header = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=2300000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tParent\tChild
"""
    rows = {}
    def add(pos,c,p,phase,dp=20,gq=30,ref="A"):
        assert pos not in rows
        parent = f"{p}:25:{gq}:{phase}"
        child = f"{c}:{dp}:30:{phase}"
        rows[pos] = f"chr1\t{pos}\tv{pos}\t{ref}\tG\t.\tPASS\t.\tGT:DP:GQ:PS\t{parent}\t{child}\n"
    for block in range(12):
        base = block*100000+1
        phase = base
        for i in range(100):
            # Vary the transmitted side, parental match, and dissimilarity threshold.
            child = ("1|0" if block in (3,4) else "0|1") if i<(40 if block==5 else 50) else "0/0"
            parent = "1|0" if block in (2,4) else "0|1"
            if block==6:
                parent = "0/0"
                child = "0/0"
            add(base+i*500,child,parent,phase)
        c = "0|1" if block in (1,3,8) else "1|0"
        p = "1/1" if block==8 else "0/0"
        add(base+25100,c,p,".",ref="AC")
        if block==7:
            add(base+25200,c,p,".")
        if block==9:
            add(base+1999,c,p,".")
        if block==10:
            add(base+25300,"0|1",p,".")
        if block==11:
            add(base+25400,c,p,".",dp=19,gq=29)
            add(base+25510,c,p,".",dp=19)
            add(base+25600,c,p,".",gq=29)
    add(1200001,"0|1","0|1",1200001)
    add(1205000,"1|0","0/0",".")
    add(1210000,"0|1","0|1",1200001)
    add(1500000,"0|1","0/0",".")
    (path/"family.vcf").write_bytes((header+"".join(rows[k] for k in sorted(rows))).encode())
    single = "".join(rows[k] for k in sorted(rows) if k not in (1125401,1125601))
    (path/"depth.vcf").write_bytes((header+single).encode())
    (path/"targets.bed").write_bytes(b"chr1\t0\t999999\nchr1\t1000000\t1025150\n")
    (path/"exclude.bed").write_bytes(b"chr1\t25101\t25102\n")
    return len(rows)

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def table(file):
    with file.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def verify(a,path):
    source = a.source.resolve()
    jar = a.jar.resolve()
    (path/"R").mkdir()
    for name,pin in PINS.items():
        f = source/"R"/name
        if sha(f)!=pin:
            raise ValueError(f"Restore {name} at {REV}")
        shutil.copyfile(f,path/"R"/name)
    n = fixture(path)
    (path/"check.R").write_text(SCRIPT, encoding="utf8")
    env = dict(os.environ,LC_ALL="C",LANG="C",TEMP=str(path),TMP=str(path),TMPDIR=str(path))
    if (source/"Rlib").is_dir():
        env["R_LIBS_USER"] = str(source/"Rlib")
    subprocess.run([a.rscript,"--vanilla","check.R"],cwd=path,env=env,check=True,timeout=360)
    args = [a.java,"-jar",jar,"duonovo","classify","--proband","Child"]
    def run(name,file,opts,code):
        proc = subprocess.run([*args,"--vcf",file,"--out",name,*opts],cwd=path,env=env,
                              capture_output=True,timeout=120)
        message = (proc.stdout+proc.stderr).decode(errors="replace")
        if proc.returncode!=code:
            raise ValueError((code,proc.returncode,message))
        if code:
            assert ("SKIP3" if code==3 else "FAIL2") in message
            assert not (path/name/"candidates.tsv").exists()
    report={}
    for name,opts in (("default",[]),("both",["--test","both"]),
                      ("target",["--test","both","--targets","targets.bed","--exclude","exclude.bed",
                                 "--ibd","1","--non-ibd","39"])):
        run(name,"family.vcf",opts,0)
        reference=table(path/(name+".tsv"))
        actual=table(path/name/"candidates.tsv")
        assert len(actual)==len(reference)>0,(name,len(actual),len(reference))
        for row,expected in zip(actual,reference):
            for k,v in expected.items():
                if row[k]!=v:
                    raise AssertionError((name,expected["start"],k,v,row[k]))
        counts={v["classification"]:int(v["count"]) for v in table(path/name/"summary.tsv")}
        for label,total in counts.items():
            assert total==sum(r["duoNovo_classification"]==label for r in reference)
        assert sum(counts.values())==len(actual)
        if name=="default":
            assert len(counts)==5 and min(counts.values())>0
        report[name]=dict(candidates=len(actual),matched_fields=len(reference)*len(reference[0]),counts=counts)
    # A deliberate difference from the source when no row fails both quality tests.
    run("depth_only","depth.vcf",[],0)
    def at(table_path):
        rows = table(table_path)
        assert len(rows)==17
        return {row["start"]:(row["duoNovo_classification"],row["QC_fail_step"]) for row in rows}
    original=at(path/"depth_only.tsv")
    java=at(path/"depth_only/candidates.tsv")
    assert original.keys()==java.keys()
    delta={k:{"R":original[k],"Java":java[k]} for k in original if original[k]!=java[k]}
    assert delta=={
        "1125101":{"R":("on_multi_denovo_haplotype","NA"),"Java":("de_novo","NA")},
        "1125511":{"R":("on_multi_denovo_haplotype","NA"),"Java":("failed_QC","low_depth")},
    },delta
    run("missing","absent.vcf",[],3)
    run("cutoff","family.vcf",["--ibd","40"],2)
    return dict(jar_sha256=sha(jar),revision=REV,source_sha256=PINS,synthetic_records=n,
                comparisons=report,depth_only_differences=delta,missing_exit=3,invalid_cutoff_exit=2)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--java",required=True)
    for k in ("jar","out","source"):
        p.add_argument("--"+k,required=True,type=Path)
    p.add_argument("--rscript",default=shutil.which("Rscript") or "C:/Program Files/R/R-4.6.1/bin/Rscript.exe")
    a=p.parse_args()
    if not __debug__ or a.out.exists():
        raise ValueError("Use enabled assertions and a new destination")
    with tempfile.TemporaryDirectory() as temp:
        report=verify(a,Path(temp))
    with a.out.open("x",encoding="utf-8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")

if __name__=="__main__":
    main()
