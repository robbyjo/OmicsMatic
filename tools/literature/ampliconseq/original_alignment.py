"""Align complete public cell-line libraries and validate the reference panel dictionary."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile

def read_dictionary(path):
    out={}
    for line in path.read_text().splitlines():
        if line.startswith("@SQ"):
            row=dict(x.split(":",1) for x in line.split("\t")[1:])
            out[row["SN"]]=(row["LN"],row["M5"])
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("control","reads","index","fasta","bwa","samtools","out"):p.add_argument("--"+key,required=True,type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    dictionary=a.control/"NGTAS_377amplicons_no_primers_0based_b37.intervals"
    assert read_dictionary(dictionary)==read_dictionary(a.fasta.with_suffix(".dict"))
    with a.index.open("rb") as stream:assert hashlib.file_digest(stream,"md5").hexdigest()=="72b5073ba6843a56e78a84999b09d30b"
    import shutil
    with tarfile.open(a.index) as archive:
        found=set()
        for ent in archive:
            ext=Path(ent.name).suffix
            if ext not in {".bwt",".sa",".amb",".ann",".pac"} or not ent.isfile():continue
            assert ext not in found
            with archive.extractfile(ent) as src,Path(str(a.fasta)+ext).open("xb") as dst:shutil.copyfileobj(src,dst,2**20)
            found.add(ext)
        assert found=={".bwt",".sa",".amb",".ann",".pac"}
    with (a.control/"NGTAS_NA12878_10ng_fastq_annotation_file.txt").open() as f:
        rows=[r for r in csv.DictReader(f,delimiter="\t") if r["perc_DNA"] in {"100","80","40","0"}]
    def align(r):
        lib=r["Barcode"];stem=f"{r['Pool']}.{lib}.{r['Run']}.s_{r['Lane']}"
        mate=[a.reads/f"{stem}.r_{i}.fq.gz" for i in (1,2)]
        output=a.out/(lib+".bam")
        rg="@RG\\tID:"+lib+"\\tSM:"+r["ID"]+"\\tPL:ILLUMINA\\tLB:"+lib
        with (a.out/(lib+".alignment.log")).open("wb") as err:
            bwa=subprocess.Popen([a.bwa,"mem","-K","10000000","-t","4","-R",rg,a.fasta,*mate],stdout=subprocess.PIPE,stderr=err)
            sort=subprocess.Popen([a.samtools,"sort","-@","2","-m","768M","-o",output,"-"],stdin=bwa.stdout,stderr=err)
            bwa.stdout.close()
            if sort.wait() or bwa.wait():raise RuntimeError("Alignment failed for "+lib)
        subprocess.run([a.samtools,"index",output],check=True)
        subprocess.run([a.samtools,"quickcheck",output],check=True)
        total=int(subprocess.check_output([a.samtools,"view","-c",output]))
        mapped=int(subprocess.check_output([a.samtools,"view","-c","-F","4",output]))
        if min(total,mapped)<=0:raise ValueError("Empty input or alignment")
        return lib,r["ID"],str(output.resolve()),total,mapped
    with ThreadPoolExecutor(max_workers=3) as exe:result=list(exe.map(align,rows))
    with (a.out/"samples.tsv").open("x") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["ID","Sample","BAM"]);w.writerows(x[:3] for x in result)
    (a.out/"alignment.json").write_text(json.dumps({"libraries":len(result),"total_records":sum(x[3] for x in result),"mapped_records":sum(x[4] for x in result),"reference_contigs":len(read_dictionary(dictionary))},indent=2)+"\n")

if __name__=="__main__":main()
