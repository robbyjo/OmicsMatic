"""Replay the bounded two-source human donor benchmark in a new private directory."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tarfile

from hipsci_mixture import mixed
from hipsci_reads import align, select
from human_fits import cluster, execute, packaged, repeats
from human_sources import recover


def restore(record, output):
    uri = record["uri"] + "#" + str(record["generation"])
    subprocess.run(["gcloud", "storage", "cp", uri, output], check=True)
    with output.open("rb") as f:
        if output.stat().st_size != record["bytes"] or hashlib.file_digest(f, "sha256").hexdigest() != record["sha256"]:
            raise ValueError("Public reference checksum mismatch: " + output.name)


def extract_panel(archive, dest):
    expected = {"panel.bam","panel.bam.bai","author.best","author.vcf.gz","barcodes.tsv","panel.barcodes.tsv",
                "panel.original.tsv","panel.sites.vcf.gz","panel.sites.vcf.gz.tbi","panel.vcf.gz","panel.vcf.gz.tbi"}
    dest.mkdir()
    with tarfile.open(archive) as tar:
        members = [m for m in tar if m.isfile()]
        if len(members) != len(expected) or {Path(m.name).name for m in members} != expected:
            raise ValueError("Unexpected deposited panel members")
        for m in members:
            with tar.extractfile(m) as src, (dest/Path(m.name).name).open("xb") as dst:
                shutil.copyfileobj(src, dst)


def count(root, group, jar, vartrix, bam, sites, barcodes):
    out=root/group/"direct-count"
    out.mkdir()
    fasta=root/"genome/chr1.fa"
    args=["--bam",bam,"--vcf",sites,"--fasta",fasta]
    execute([vartrix,*args,"--cell-barcodes",barcodes,"--scoring-method","coverage","--mapq","30","--umi",
             "--threads","2","--out-matrix",out/"alt.mtx","--ref-matrix",out/"ref.mtx",
             "--out-barcodes",out/"barcodes.tsv","--out-variants",out/"variants.tsv"],out.parent/"direct-count.log")
    execute(["java","-jar",jar,"souporcell","count",*args,"--barcodes",barcodes,"--mapq","30","--umi","true",
             "--threads","2","--out",out.parent/"cli-count","--executable",vartrix],out.parent/"cli-count.log")


def run(opt):
    root=opt.new_study_root.resolve()
    root.mkdir(mode=0o700)
    jar=root/"final.jar"
    shutil.copyfile(opt.jar,jar)
    with jar.open("rb") as f:
        from human_benchmark import SHA
        if hashlib.file_digest(f,"sha256").hexdigest()!=SHA:
            raise ValueError("The published diagnostics require the qualified JAR")
    release=subprocess.check_output([opt.star,"--version"],text=True).strip()
    if release not in ("2.7.3a","STAR_2.7.3a"):
        raise ValueError("The published genomic index requires STAR 2.7.3a")
    docs=Path(__file__).resolve().parents[3]/"docs/literature"
    pbmc=root/"pbmc"
    hipsci=root/"hipsci"
    genome=root/"genome"
    originals=root/"originals"
    for d in (pbmc,hipsci,genome,originals,root/"mixture",hipsci/"star273"):
        d.mkdir()
    panel=originals/"demuxlet-blood-panel.tar.gz"
    restore(json.loads((docs/"popscle/REFERENCE-GCS.json").read_text()),panel)
    extract_panel(panel,root/"demuxlet")
    index = json.loads((docs/"arriba/UPSTREAM-INDEX-GCS.json").read_text())["objects"]
    rows=[r for r in index if "2.7.3a" in r["index_versions"]]
    if len(rows)!=15:
        raise ValueError("Expected the 15 matching STAR index members")
    for r in rows:
        restore(r,hipsci/"star273"/Path(r["relative"]).name)
    recover(hipsci/"source", originals, None)
    with gzip.open(originals/"Homo_sapiens.GRCh37.dna.chromosome.1.fa.gz","rb") as src, (genome/"chr1.fa").open("xb") as sink:
        shutil.copyfileobj(src,sink)
    subprocess.run(["samtools","faidx",genome/"chr1.fa"],check=True)
    select(hipsci/"source",hipsci/"selected")
    align(hipsci/"selected",hipsci/"star273",opt.star,hipsci/"aligned",3)
    panel_dir=root/"demuxlet"
    sites=hipsci/"sites.vcf.gz"
    subprocess.run(["bcftools","view","-t","1","-m2","-M2","-v","snps","-G","-Oz","-o",sites,panel_dir/"author.vcf.gz"],check=True)
    subprocess.run(["bcftools","index","-t",sites],check=True)
    for s in (sites,panel_dir/"panel.sites.vcf.gz"):
        subprocess.run(["bcftools","norm","--check-ref","e","-f",genome/"chr1.fa","-Ou",s],check=True,stdout=subprocess.DEVNULL)
    count(root,"pbmc",jar,opt.vartrix,panel_dir/"panel.bam",panel_dir/"panel.sites.vcf.gz",panel_dir/"panel.barcodes.tsv")
    count(root,"hipsci",jar,opt.vartrix,hipsci/"aligned/tagged.bam",sites,hipsci/"selected/barcodes.tsv")
    mixed(hipsci/"direct-count",hipsci/"selected/source-truth.tsv",root/"mixture/count",32)
    for group,k in [("pbmc",4),("hipsci",2),("mixture",2)]:
        parent=root/group
        counts=parent/("count" if group=="mixture" else "direct-count")
        pack_counts=counts if group=="mixture" else parent/"cli-count/results"
        cluster(opt.souporcell_bin,counts,k,parent/"direct-fit",10 if group=="mixture" else 4)
        packaged(jar,pack_counts,k,parent/"cli-assign",binaries=opt.souporcell_bin)
        cluster(opt.souporcell_bin,counts,k,parent/"direct-four",4)
        packaged(jar,counts,k,parent/"packaged-four",4,binaries=opt.souporcell_bin)
        repeats(jar,opt.souporcell_bin,counts,k,parent/"direct-fit/clusters_tmp.tsv",parent/"repeats",4)
    subprocess.run(["python3","-B",Path(__file__).with_name("human_benchmark.py"),root,root/"HUMAN-BENCHMARK.json"],check=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("new_study_root",type=Path)
    parser.add_argument("--jar",required=True,type=Path)
    parser.add_argument("--star",required=True,type=Path,help="Genomic STAR 2.7.3a")
    parser.add_argument("--vartrix",required=True,type=Path)
    parser.add_argument("--souporcell-bin",required=True,type=Path)
    run(parser.parse_args())
