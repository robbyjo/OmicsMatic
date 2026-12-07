"""Recover the damage-repaired MT reads for the six deposited P045 BAMs using ENA indexes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import urlencode

URL = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urlencode(dict(
    accession="PRJEB98562", result="read_run", format="json", limit=10000,
    fields="run_accession,sample_alias,sample_title,submitted_ftp,submitted_md5,submitted_bytes"))
# The authors report using damage-repaired libraries where available. The publication
# does not specify minimum depth or consensus thresholds for these mtDNA FASTAs.
PROFILES = {"primary": (30, 30, 3), "sensitivity": (20, 20, 1)}


def fetch(url):
    return subprocess.check_output(["curl","--fail","--silent","--show-error","--location","--retry","3",
                                    "--retry-all-errors","--connect-timeout","15","--max-time","120",url])


def sam(*args):
    return subprocess.check_output(["samtools", *map(str,args)])


def recover_sample(job):
    row, folder = job
    run = row["run_accession"]
    size = dict(zip(row["submitted_ftp"].split(";"), map(int,row["submitted_bytes"].split(";")), strict=True))
    md5 = dict(zip(row["submitted_ftp"].split(";"), row["submitted_md5"].split(";"), strict=True))
    bam, = [u for u in size if u.endswith(".bam")]
    bai, = [u for u in size if u.endswith(".bam.bai")]
    if bai != bam + ".bai" or not bam.startswith("ftp.sra.ebi.ac.uk/vol1/run/"):
        raise ValueError("Unexpected ENA source for " + run)
    out = folder / run
    out.mkdir()
    index = out / "source.bai"
    index.write_bytes(fetch("http://" + bai))
    if index.stat().st_size != size[bai] or hashlib.md5(index.read_bytes()).hexdigest() != md5[bai]:
        raise ValueError("ENA index checksum mismatch: " + run)
    uri = "http://" + bam + "##idx##" + str(index.resolve())
    regional = out / "damage-repaired-mt.bam"
    sam("view", "--no-PG", "-b", "-d", "RG:dr", "-o", regional, uri, "MT")
    sam("quickcheck", regional)
    sam("index", regional)
    header = sam("view","-H", regional).decode().splitlines()
    if not any(line.startswith("@SQ\tSN:MT\tLN:16569") for line in header):
        raise ValueError("Unexpected MT coordinates: " + run)
    reads = int(sam("view", "-c", regional))
    if not reads or reads != int(sam("view","-c","-d","RG:dr",regional,"MT")):
        raise ValueError("Damage-repaired read group missing or mismatched: " + run)
    sequences = {}
    for profile,(map_q,base_q,depth) in PROFILES.items():
        result = sam("consensus","-a","-m","simple","-r","MT","--min-MQ",map_q,
                     "--min-BQ",base_q,"-d",depth,"-c","0.75",regional).decode().splitlines()
        if result[0].split()[0] != ">MT":
            raise ValueError("Unexpected consensus header")
        sequence = "".join(result[1:]).upper()
        if not sequence or set(sequence)-set("ACGTN"):
            raise ValueError("Unexpected consensus alphabet")
        sequences[profile] = sequence
    record = dict(run=run, lab_id=row["sample_alias"], sample_title=row["sample_title"],
                  source_bam="http://"+bam, archive_bam_md5=md5[bam], archive_bam_bytes=size[bam],
                  archive_index_md5=md5[bai], index_bytes=size[bai], mitochondrial_reads=reads,
                  read_group="dr", region="MT", reference_length=16569,
                  regional_bam_sha256=hashlib.sha256(regional.read_bytes()).hexdigest())
    record["consensus"] = {name:dict(length=len(sequence), n_bases=sequence.count("N"),
                                       sha256=hashlib.sha256(sequence.encode()).hexdigest())
                            for name,sequence in sequences.items()}
    return record,sequences


def recover(folder):
    rows=json.loads(fetch(URL))
    if not rows or len({r["run_accession"] for r in rows}) != len(rows):
        raise ValueError("Empty or duplicate ENA records")
    folder.mkdir()
    with ThreadPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(recover_sample, [(r,folder) for r in sorted(rows,key=lambda r:r["run_accession"])]))
    for profile in PROFILES:
        (folder/(profile+".fasta")).write_bytes("".join(">"+r["lab_id"]+"\n"+seq[profile]+"\n"
                                                       for r,seq in results).encode("ascii"))
    report=dict(ena=URL, samtools=sam("--version").splitlines()[0].decode(), profiles=PROFILES,
                consensus_agreement_fraction=0.75, source_bam_check="Indexed MT region only; complete BAM checksums from ENA metadata.",
                records=[r for r,seq in results])
    (folder/"recover.json").write_bytes((json.dumps(report,indent=2)+"\n").encode())
    print("Recovered public indexed damage-repaired MT reads for",len(rows),"runs")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    recover(p.parse_args().out)
