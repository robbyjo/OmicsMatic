"""Restore the unmodified ExpansionHunter v5 release, its example and paper-independent HG002 inputs."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess as sp
import tarfile
import urllib.request

TAG = "9f5db1d4ab72016b2d93330b9792842d71582622"
BINARY = "https://github.com/Illumina/ExpansionHunter/releases/download/v5.0.0/ExpansionHunter-v5.0.0-linux_x86_64.tar.gz"
SOURCE = "https://codeload.github.com/Illumina/ExpansionHunter/tar.gz/" + TAG
ARCHIVES = {"binary.tgz": (BINARY, "ebf3ec0ace6e6e3bbce12c26463da5d9f8e16374eff1ad10f0f1a9123050fa86"), "source.tgz": (SOURCE, "092aa7578d0d159434d797463ce9eff50b336230d3460925ade97ba178a4f518")}
INSTALL = Path.home() / ".local/opt/omicsmatic/expansionhunter/5.0.0"
CALLER = INSTALL / "bin/ExpansionHunter"
GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/"
ASSAY = GIAB + "data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam"
BENCH = GIAB + "release/AshkenazimTrio/HG002_NA24385_son/"
SMALL = BENCH + "NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
TANDEM = BENCH + "TandemRepeats_v1.0/GRCh38/HG002_GRCh38_TandemRepeats_v1.0.1"
REFERENCE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz"
LOCUS = {"HTT", "CSTB", "DMPK", "CACNA1A", "GIPC1", "AR"}
CHROMS = ["chr4", "chr19", "chr21", "chrX"]

def sha(p):
    with Path(p).open("rb") as f: return hashlib.file_digest(f, "sha256").hexdigest()

def save(path, obj):
    path.write_text(json.dumps(obj, indent=2) + "\n")

def download(url, dest):
    if not dest.exists():
        tmp = dest.with_name(dest.name + ".partial")
        urllib.request.urlretrieve(url, tmp)
        tmp.replace(dest)
    return dest

def call(*args, **kwargs):
    return sp.run(list(args), check=True, **kwargs)

def unpack(root):
    for name, (url, digest) in ARCHIVES.items():
        file = download(url, root / name)
        assert sha(file) == digest, name
        with tarfile.open(file) as tar:
            for member in tar:
                if not member.isfile(): continue
                parts = Path(member.name).parts[1:]
                if not parts or ".." in parts: raise ValueError(member.name)
                if name == "binary.tgz":
                    out = INSTALL.joinpath(*parts)
                elif parts[0] == "example":
                    out = root.joinpath(*parts)
                else: continue
                out.parent.mkdir(parents=True, exist_ok=True)
                data = tar.extractfile(member).read()
                if out.exists(): assert out.read_bytes() == data, out
                else:
                    out.write_bytes(data)
                    out.chmod(member.mode & 0o755)
    call("samtools", "faidx", root / "example/input/reference.fa")

def query(url, regions):
    return sp.check_output(["tabix", url, *regions], text=True).splitlines()

def human(root):
    h = root / "human"; h.mkdir(exist_ok=True)
    refs = root / "references"; refs.mkdir(exist_ok=True)
    if not all((refs / (c + ".analysis.fa.gz")).is_file() for c in CHROMS):
        exact = download(REFERENCE, root / "analysis-set.fna.gz")
        md5s = urllib.request.urlopen(REFERENCE.rsplit("/",1)[0]+"/md5checksums.txt").read().decode()
        vendor_md5 = next(l.split()[0] for l in md5s.splitlines() if l.rstrip().endswith("/"+REFERENCE.rsplit("/",1)[1]))
        with exact.open("rb") as f: assert hashlib.file_digest(f,"md5").hexdigest() == vendor_md5
        with gzip.open(exact,"rb") as incoming:
            dest = None
            for line in incoming:
                if line.startswith(b">"):
                    if dest: dest.close()
                    c = line[1:].split()[0].decode()
                    dest = gzip.open(refs/(c+".analysis.fa.gz"),"wb",compresslevel=1) if c in CHROMS else None
                    if dest: dest.write((">"+c+"\n").encode())
                elif dest: dest.write(line)
            if dest: dest.close()
    fa = refs / "genome.fa"
    checks = {}
    with fa.open("wb") as out:
        for c in CHROMS:
            file = refs / (c + ".analysis.fa.gz")
            with gzip.open(file, "rb") as f:
                assert f.readline().strip() == (">" + c).encode()
                out.write((">" + c + "\n").encode()); md5 = hashlib.md5(); n = 0
                for line in f:
                    out.write(line); seq = line.strip().upper(); md5.update(seq); n += len(seq)
            checks[c] = dict(length=n, md5=md5.hexdigest(), archive_sha256=sha(file))
    call("samtools", "faidx", fa)
    # Independently corroborate the actual full primary chromosome identities, not only their names.
    rg = "https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dict"
    lines = urllib.request.urlopen(rg).read().decode().splitlines()
    for c, info in checks.items():
        row = next(line for line in lines if ("\tSN:"+c+"\t") in line)
        assert ("\tM5:"+info["md5"]) in row and ("\tLN:"+str(info["length"])+"\t") in row
    full = json.loads((INSTALL/"variant_catalog/hg38/variant_catalog.json").read_text())
    catalog = [l for l in full if l["LocusId"] in LOCUS]
    assert len(catalog) == len(LOCUS)
    regions, small, truth = [], [], {}
    for locus in catalog:
        loc = locus["ReferenceRegion"]
        if isinstance(loc, str): loc = [loc]
        c, start, _ = re.split("[:-]", loc[0]); end = int(loc[-1].rsplit("-",1)[1]); start = int(start)
        # Complete reads overlapping 16 kb around each locus, with a 4 kb buffer for selected small variants.
        region = f"{c}:{start-8000}-{end+8000}"
        regions.append(region)
        if c == "chrX": continue
        candidates = query(SMALL, [f"{c}:{start-3500}-{end+3500}"]); by_gt = {}
        for v in candidates:
            f = v.split("\t"); pos = int(f[1]); ref, alt = f[3:5]
            if f[6] != "PASS" or len(ref)!=1 or len(alt)!=1 or min(abs(pos-start),abs(pos-end))<175: continue
            gt = f[9].split(":")[0].replace("|","/")
            if gt not in {"0/1","1/0","1/1"}: continue
            by_gt.setdefault(gt.replace("1/0","0/1"), []).append((abs(pos-start),pos,ref,alt,v))
        for gt, variants in sorted(by_gt.items()):
            _, pos, ref, alt, raw = min(variants); name = f"GIAB_{c}_{pos}"
            small.append(dict(LocusId=name, VariantType="SmallVariant", LocusStructure=f"({ref}|{alt})", ReferenceRegion=f"{c}:{pos-1}-{pos}"))
            truth[name] = {"genotype":gt,"vcf":raw}
    save(h/"catalog.json",catalog+small); save(h/"truth-small.json",truth)
    (h/"truth-repeat.vcf.rows").write_text("\n".join(query(TANDEM+".vcf.gz",regions))+"\n")
    (h/"truth-tier1.bed.rows").write_text("\n".join(query(TANDEM+"_Tier1.bed.gz",regions))+"\n")
    (h/"regions.txt").write_text("\n".join(regions)+"\n")
    tmp = h/"regional.bam"
    call("samtools","view","-M","-b","--no-PG","-o",tmp,ASSAY,*regions)
    bam = h/"HG002.bam"
    call("samtools","sort","--no-PG","-o",bam,tmp); call("samtools","index",bam)
    cram = h/"HG002.cram"
    call("samtools","view","--no-PG","-C","-T",fa,"-o",cram,bam); call("samtools","index",cram)
    assert int(sp.check_output(["samtools","view","-c",bam])) == int(sp.check_output(["samtools","view","-T",fa,"-c",cram]))
    # Empty but indexed local alignment distinguishes missing-evidence calls from homozygous reference.
    header = sp.check_output(["samtools","view","-H","--no-PG",bam])
    call("samtools","view","--no-PG","-b","-o",h/"empty.bam",input=header); call("samtools","index",h/"empty.bam")
    save(root/"ORIGINAL-RUNTIME.json",dict(status="PASS",version="5.0.0",tag_commit=TAG,tag_license="Apache-2.0",executable_sha256=sha(CALLER),archive_sha256={k:v[1] for k,v in ARCHIVES.items()},assay=ASSAY,coverage_design="Full alignments overlapping six targeted 16 kb windows from GIAB HG002 NIST 2x250, against four verified complete GRCh38 primary chromosomes. External loci and their mates need not be present in these regional BAMs.",short_variant_benchmark=SMALL,repeat_benchmark=TANDEM,reference_dictionary=rg,primary_chromosomes=checks,alignment_records=int(sp.check_output(["samtools","view","-c",bam])),curated_repeat_loci=len(catalog),independent_small_variant_loci=len(small),runtime_install="$HOME/.local/opt/omicsmatic/expansionhunter/5.0.0/bin/ExpansionHunter"))
if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("root", type=Path); a=p.parse_args()
    r = a.root.resolve(); os.umask(0o077);r.mkdir(exist_ok=True);os.chdir(r)
    unpack(r);human(r)
