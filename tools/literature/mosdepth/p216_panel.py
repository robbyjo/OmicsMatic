"""Compare the original MosCoverY v1 coverage step and its R normalization on a public NIST calibration slice."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import gzip
from itertools import zip_longest
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from urllib.request import urlopen

REF = "https://raw.githubusercontent.com/ValeraKus/mLOY_Exomes/9244f6760b0a3200ad45389a65798217a05a49dc/"
SOURCE = ("https://s3.amazonaws.com/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/"
          "HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam")
GROUPS = "exome_capture_matched_intervals.groups.bed"
REGIONS = "exome_capture_matched_intervals.bed"
NORMALIZER = "4_NormalizeByGCcontentGroups.R"
BAI_MD5 = "9d0218df76ab404cf01e87b453f19458"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepare(work, source_manifest):
    """Build a task-private slice without downloading the 74,680,242,384-byte whole alignment."""
    if work.exists() and any(work.iterdir()):
        raise ValueError("Prepare in a new or empty private working directory")
    refs, giab = work/"refs", work/"giab"
    refs.mkdir(parents=True,exist_ok=True)
    giab.mkdir(exist_ok=True)
    info = json.loads(source_manifest.read_bytes())["sources"]
    for name, category in ((GROUPS,"resources"),(REGIONS,"resources"),(NORMALIZER,"scripts")):
        key = category+"/"+name
        target = refs/name
        if not target.exists():
            target.write_bytes(urlopen(REF+key,timeout=120).read())
        if digest(target) != info[key]["sha256"]:
            raise ValueError("Unexpected source bytes: "+name)
    groups = list(csv.reader((refs/GROUPS).read_text().splitlines(),delimiter="\t"))
    frequencies = Counter(r[4] for r in groups if r[3]=="0")
    group = min(int(k) for k,n in frequencies.items() if n==100)
    selected = [r for r in groups if int(r[4])==group]
    if len(selected)!=101 or sum(r[3]=="1" for r in selected)!=1:
        raise ValueError("Invalid source selection")
    for name,end in (("selected.bed",3),("selected.groups.bed",5)):
        (giab/name).write_text("".join("\t".join(r[:end])+"\n" for r in selected))
    idx = giab/"source.bai"
    if not idx.exists():
        idx.write_bytes(urlopen(SOURCE+".bai",timeout=240).read())
    if hashlib.md5(idx.read_bytes()).hexdigest() != BAI_MD5:
        raise ValueError("Upstream GIAB BAM index differs")
    bam = giab/"selected.bam"
    if not bam.exists():
        part = giab/"selected.partial.bam"
        subprocess.run(["samtools","view","-@","2","-M","-L",giab/"selected.bed","-b","-o",part,
                        "-X",SOURCE,idx],check=True)
        subprocess.run(["samtools","quickcheck",part],check=True)
        part.replace(bam)
    subprocess.run(["samtools","quickcheck",bam],check=True)
    if not Path(str(bam)+".bai").exists():
        subprocess.run(["samtools","index",bam],check=True)


def verify(work, release, jar, output, jar_sha256):
    if digest(jar) != jar_sha256:
        raise ValueError("Expected qualified JAR digest")
    giab, refs = work/"giab", work/"refs"
    original, packaged = output/"original", output/"packaged"
    original.mkdir(parents=True,exist_ok=False)
    subprocess.run([release,"-n","-t","4","--by",giab/"selected.bed","-m","1",giab/"selected.bam"],
                   cwd=original,check=True)
    subprocess.run(["java","-Xmx5g","-jar",jar,"mosdepth","coverage","--version","0.3.3",
        "--bam",giab/"selected.bam","--bed",giab/"selected.bed","--stat","median","--per-base","false",
        "--out",packaged],check=True)
    return compare(work, original, packaged, jar_sha256, output/"rescored")


def compare(work, original, packaged, jar_sha256, score):
    inputs = (original/"1.regions.bed.gz",packaged/"results/regions.bed.gz")
    def records(p):
        with gzip.open(p,"rt") as f:
            return [(c,int(start),int(end),Decimal(value)) for c,start,end,value in csv.reader(f,delimiter="\t")]
    truth, native = map(records,inputs)
    if len(truth)!=101 or truth != native:
        raise RuntimeError("Ordered reference regions or original median depths differ")
    normalized = []
    for i,src in enumerate(inputs):
        directory=score/str(i)
        directory.mkdir(parents=True,exist_ok=False)
        shutil.copyfile(src,directory/"1.regions.bed.gz")
        subprocess.run(["Rscript","--vanilla",work/"refs"/NORMALIZER,"1.regions.bed.gz",
                        work/"giab/selected.groups.bed"],cwd=directory,check=True,capture_output=True)
        normalized.append((directory/"out_files/normYcov.1.txt").read_bytes())
    pieces=normalized[0].decode().strip().split("\t")
    if normalized[0]!=normalized[1] or len(pieces)!=2 or pieces[0]!="1" or not Decimal(pieces[1]).is_finite():
        raise RuntimeError("Original matched-exon normalization did not reproduce a finite calibration result")
    return dict(jar_sha256=jar_sha256,original_mosdepth="0.3.3",original_MosCoverY_commit="9244f6760b0a3200ad45389a65798217a05a49dc",
        source_bam=SOURCE,source_bam_bytes=74680242384,source_bam_md5="72721742ea4a90a8301e1086496d82c1",
        source_index_md5=BAI_MD5,as_released_panel=REGIONS,panel_sha256=digest(work/"refs"/REGIONS),
        matching_table_sha256=digest(work/"refs"/GROUPS),normalizer_sha256=digest(work/"refs"/NORMALIZER),
        selection="Smallest integer published subclass containing 100 autosomal controls and one Y exon",
        compared_median_regions=len(truth),ordered_coordinates_and_all_medians_exact=True,
        original_normalized_outputs_byte_equal_and_finite=True,raw_study_participant_replay=False,
        scope="The public NIST HG002 independent HiFi calibration uses the paper's reference exon group. Full study alignments and participant-specific estimates were not evaluated.")


def windows(work, original, native):
    files=(original/"1.regions.bed.gz",native/"results/regions.bed.gz")
    n=0
    with gzip.open(files[0],"rb") as direct, gzip.open(files[1],"rb") as packaged:
        for a,b in zip_longest(direct,packaged):
            if a!=b:
                raise RuntimeError("Original 0.3.11 P214-style median window records differ")
            n+=1
    if n!=114455:
        raise RuntimeError("Unexpected GRCh38 chrY window count")
    return dict(original_version="0.3.11",window_bases=500,all_decompressed_rows_equal=True,compared_rows=n,
                scope="The P214 window settings on chromosome Y of the same independent public HG002 slice.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work",required=True,type=Path)
    ap.add_argument("--source-manifest",required=True,type=Path)
    ap.add_argument("--jar",required=True,type=Path)
    ap.add_argument("--jar-sha256",required=True)
    ap.add_argument("--mosdepth",required=True,type=Path)
    ap.add_argument("--mosdepth-0-3-11",type=Path,required=True)
    ap.add_argument("--out",required=True,type=Path,help="New private directory")
    ap.add_argument("--receipt",required=True,type=Path)
    a=ap.parse_args()
    if a.receipt.exists() or a.out.exists():
        raise SystemExit("The output directory and technical receipt must be new")
    work=a.work.resolve()
    prepare(work,a.source_manifest)
    data=verify(work,a.mosdepth.resolve(),a.jar.resolve(),a.out.resolve(),a.jar_sha256)
    direct=a.out.resolve()/"original-p214"
    direct.mkdir()
    native=a.out.resolve()/"native-p214"
    subprocess.run([a.mosdepth_0_3_11.resolve(),"--threads","3","--by","500","--no-per-base","--use-median",
                    "--chrom","chrY",direct/"1",work/"giab/selected.bam"],check=True)
    subprocess.run(["java","-Xmx5g","-jar",a.jar.resolve(),"mosdepth","coverage","--version","0.3.11",
                    "--bam",work/"giab/selected.bam","--window","500","--stat","median","--per-base","false",
                    "--chrom","chrY","--out",native],check=True)
    data["p214_settings_on_independent_slice"]=windows(work,direct,native)
    a.receipt.write_text(json.dumps(data,indent=2)+"\n")
