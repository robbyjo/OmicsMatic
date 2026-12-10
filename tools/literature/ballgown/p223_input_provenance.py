"""Bind public P223 paired reads, alignment provenance, annotation and CTAB products."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import shlex
import subprocess

PAIRS = 250_000
TABLES = {"e_data.ctab", "i_data.ctab", "t_data.ctab", "e2t.ctab", "i2t.ctab"}
INDEX = "1bbb761c9e1b33eda3f6daf087dec08689b1df48efc4964581f9a3d39b863188"
ANNOTATION = "de458244359b146e6ab9f902610c37c673e4d049bcbd7ab4a617897bc15728a9"
# SHA-256 of the canonical JSON containing the eight index member digests in P223-INDEX.json.
MEMBER_HASH = "814e890977d50075c1c552082bf4f1dc70f7f4191d766e54df27def1b8eebc81"
COMP = bytes.maketrans(b"ACGTRYMKBDHVN", b"TGCAYRKMVHDBN")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def recipe_id(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(",",":")).encode()).hexdigest()


def recipe(stage):
    ref = stage / "refs"
    settings = json.loads((ref / "references.json").read_text())
    members = settings["index_members"]
    require(settings["index_sha256"] == INDEX and settings["selected_contig"] == "22" and
            recipe_id(members) == MEMBER_HASH and settings["chromosome_annotation_sha256"] == ANNOTATION,
            "Unexpected chromosome 22 reference identity")
    require(digest(ref/"gencode.v31.chr22.gtf") == ANNOTATION, "Chromosome 22 annotation changed")
    for filename, expected in members.items():
        require(digest(ref/"hisat-index"/filename) == expected, "Changed index member " + filename)
    bins = ref / "private-ubuntu/usr/bin"
    return {"schema":1,"index_sha256":INDEX,"index_members":members,"gtf_sha256":ANNOTATION,
            "binaries":{k:digest(bins/k) for k in ("hisat2","hisat2-align-s","stringtie")},
            "samtools":subprocess.check_output(["samtools","--version-only"]).decode().strip(),
            "chromosome":"22","paired_spots":PAIRS,"hisat2_args":["--dta","--seed","0","-p","2"],
            "strand_option":"unstranded defaults","sort_args":["sort","-m","256M"],
            "view_args":["view","-bo"],"stringtie_args":["-e","-B","-p","1"]}


def verified_manifest(stage, cohort, products):
    with (stage/"samples.tsv").open(newline="") as f:
        rows = list(csv.reader(f,delimiter="\t"))
    expected = [["sample","directory"]]
    require(len(cohort) == len(products) == 16, "Expected sixteen library records")
    for i,(c,r) in enumerate(zip(cohort,products,strict=True)):
        label,run,day,rep = f"GSM{8414381+i}", f"SRR{29932345-i}", (0,10,20,26)[i//4], i%4+1
        require((c["sample_alias"],c["run_accession"],c["day"],c["replicate"]) == (label,run,day,rep) and
                (r["sample"],r["run"],r["day"],r["replicate"],r["pairs"]) == (label,run,day,rep,PAIRS),
                f"Incorrect study sample, run or time point at row {i+1}")
        expected.append([label,"quant/"+run])
    require(rows == expected, "Manifest does not match the ordered GEO samples and accession directories")


def check_receipt(stage, row, record, config, allow_legacy):
    run = row["run_accession"]
    folder = stage/"reads"/run
    source = json.loads((folder/"pairs.json").read_text())
    names = {f"{run}_{mate}.fastq.gz" for mate in (1,2)}
    require(source["metadata"] == row and source["source"] == f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
            and (source["first_spot"],source["last_spot"],source["pairs"]) == (1,PAIRS,PAIRS)
            and set(source["sha256"]) == names and source["sha256"] == record["source_pairs"], f"{run}: wrong source or mate hashes")
    require(all(digest(folder/name) == source["sha256"][name] for name in names), f"{run}: FASTQ bytes changed")
    require((record["sample"],record["run"],record["day"],record["replicate"],record["pairs"],record["selected_contig"]) ==
            (row["sample_alias"],run,row["day"],row["replicate"],PAIRS,config["chromosome"]), f"{run}: wrong quantification metadata")
    if "reference_recipe_sha256" in record or not allow_legacy:
        require(record.get("reference_recipe_sha256") == recipe_id(config),
                f"{run}: source or recipe differs, or only an old receipt exists. Quantify in a fresh directory.")
    out = stage/"quant"/run
    require(set(record["outputs"]) == TABLES and all(digest(out/k) == v for k,v in record["outputs"].items()),
            f"{run}: wrong CTAB file set or hash")

def program_chain(bam):
    header = subprocess.check_output(["samtools","view","--no-PG","-H",bam],text=True)
    records = []
    for line in header.splitlines():
        if line.startswith("@PG\t"):
            tags = dict(t.split(":",1) for t in line.split("\t")[1:])
            cl = tags["CL"]
            if cl.startswith('"') and cl.endswith('"'):
                cl = cl[1:-1]
            records.append((tags,shlex.split(cl)))
    return records


def check_headers(stage, run, cfg):
    ref = stage/"refs"; folder = stage/"quant"/run
    bam, region = folder/"all.sorted.bam", folder/"chr22.bam"
    full, chrom = program_chain(bam), program_chain(region)
    require(len(full) == 2 and len(chrom) == 3 and chrom[:2] == full, f"{run}: unexpected BAM program chain")
    tags, args = full[0]
    bins = ref/"private-ubuntu/usr/bin"
    prefix = [str(bins/"hisat2-align-s"),"--wrapper","basic-0",*cfg["hisat2_args"],"-x",str(ref/"hisat-index/genome")]
    require(tags["PN"] == "hisat2" and tags["VN"] == "2.2.1" and args[:-4] == prefix and
            args[-4] == "-1" and args[-2] == "-2", f"{run}: wrong HISAT2 index, version or options")
    reads = stage/"reads"/run
    explicit = [str(reads/f"{run}_1.fastq.gz"), str(reads/f"{run}_2.fastq.gz")]
    fifo = re.fullmatch(r"(.*/[0-9]+)\.inpipe1", args[-3])
    require([args[-3],args[-1]] == explicit or (fifo and args[-1] == fifo[1]+".inpipe2"), f"{run}: invalid HISAT input pipes")
    ts, sort = full[1]; tv, view = chrom[2]
    require(ts["PN"] == tv["PN"] == "samtools" and
            cfg["samtools"].split("+")[0] == ts["VN"] == tv["VN"] and
            ts["PP"] == tags["ID"] and tv["PP"] == ts["ID"] and
            sort == ["samtools",*cfg["sort_args"],"-o",str(bam),"-"] and
            view == ["samtools",*cfg["view_args"],str(region),str(bam),cfg["chromosome"]],
            f"{run}: wrong regional extraction or sort command in header")
    gtf = folder/"assembled.gtf"
    with gtf.open() as f:
        first, second = f.readline().strip(), f.readline().strip()
    require(first.startswith("# ") and second == "# StringTie version 2.2.1" and
            shlex.split(first[2:]) == [str(bins/"stringtie"),str(region),*cfg["stringtie_args"],
                                      "-G",str(ref/"gencode.v31.chr22.gtf"),"-o",str(gtf)],
            f"{run}: StringTie header has wrong version, BAM, annotation or options")


def fastq_mates(folder, run):
    reads, hashes = [], []
    prefix = b"@" + run.encode() + b"."
    for mate in (1,2):
        items = [None]
        checksum = hashlib.sha256()
        with gzip.open(folder/f"{run}_{mate}.fastq.gz","rb") as f:
            for spot in range(1, PAIRS+1):
                record = [f.readline() for _ in range(4)]
                checksum.update(b"".join(record))
                head, seq, plus, qual = (x.rstrip(b"\r\n") for x in record)
                require(head.split(maxsplit=1)[:1] == [prefix+str(spot).encode()] and plus.startswith(b"+") and
                        seq and len(seq) == len(qual), f"{run}: wrong original FASTQ mate {mate} spot {spot}")
                items.append((seq,qual))
            require(not f.read(1), f"{run}: extra FASTQ records")
        reads.append(items); hashes.append(checksum.hexdigest())
    return reads, hashes


def sam_process(args, fn):
    with subprocess.Popen(["samtools","view","--no-PG",*map(str,args)],stdout=subprocess.PIPE) as proc:
        try:
            result = fn(proc.stdout)
        finally:
            proc.stdout.close()
        if proc.wait() != 0:
            raise ValueError("samtools view failed reading " + str(args))
    return result


def regional_rows(stream):
    count = 0
    check = hashlib.sha256()
    for line in stream:
        check.update(line); count += 1
    return count, check.hexdigest()


def verify_bam(stage, row, record, cfg):
    run = row["run_accession"]; folder = stage/"quant"/run
    check_receipt(stage,row,record,cfg,allow_legacy=True)
    check_headers(stage,run,cfg)
    mates, hashes = fastq_mates(stage/"reads"/run,run)
    seen = [bytearray(PAIRS+1),bytearray(PAIRS+1)]
    prefix = run.encode()+b"."
    def primary(stream):
        forward = reverse = mapped = 0
        for line in stream:
            fields = line.rstrip(b"\r\n").split(b"\t",11)
            q, flag = fields[0], int(fields[1])
            require(q.startswith(prefix), f"{run}: wrong primary query name")
            spot = int(q[len(prefix):])
            require(1 <= spot <= PAIRS and q == prefix+str(spot).encode() and flag & 1 and
                    (flag & 0xc0) in (0x40,0x80), f"{run}: invalid spot/mate flags")
            mate = int(bool(flag & 0x80))
            require(not seen[mate][spot], f"{run}: duplicate primary spot/mate {spot}/{mate+1}")
            seq, qual = fields[9:11]
            if flag & 0x10:
                seq, qual = seq.translate(COMP)[::-1],qual[::-1]
                reverse += 1
            else:
                forward += 1
            require((seq,qual) == mates[mate][spot], f"{run}: FASTQ and BAM differ at spot {spot}, mate {mate+1}")
            seen[mate][spot] = 1
            mapped += int(not (flag & 4))
        return forward, reverse, mapped
    bam = folder/"all.sorted.bam"
    forward,reverse,mapped = sam_process(["-F","2304",bam],primary)
    require(all(sum(m) == PAIRS for m in seen), f"{run}: missing primary mate")
    n,s = sam_process([bam,cfg["chromosome"]],regional_rows)
    require((n,s) == sam_process([folder/"chr22.bam"],regional_rows) and n == record["chromosome_alignment_records"],
            f"{run}: regional records differ from original indexed genome alignment")
    return hashes, {"status":"PASS","primary_mates_verified":forward+reverse,"forward_mates":forward,"reverse_mates":reverse,
                    "primary_mapped_records":mapped,"regional_records":n,"regional_sam_sha256":s,
                    "bam_program_commands_verified":True,"stringtie_header_verified":True,
                    "recipe_source":"saved-and-verified" if "reference_recipe_sha256" in record else "verified-from-first-run-headers",
                    "reference_recipe_sha256":recipe_id(cfg)}
