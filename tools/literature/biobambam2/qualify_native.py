"""Compare a released native BAM clipper to biobambam2 2.0.79, preserving each raw record and auxiliary type."""
import argparse
from collections import Counter
import gzip
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import struct
import subprocess

VERSION = "2.0.79"
SOURCE = "573881d07528c8710b73cd773d0a3253efda1c4a"


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def checked(command, **kwargs):
    return subprocess.run(list(map(str, command)), check=True, **kwargs)


def records(path):
    with gzip.open(path, "rb") as f:
        assert f.read(4) == b"BAM\1"
        integer = lambda: struct.unpack("<i", f.read(4))[0]
        f.read(integer())
        for _ in range(integer()):
            f.read(integer())
            integer()
        while True:
            buf = f.read(4)
            if not buf:
                return
            size, = struct.unpack("<i", buf)
            row = f.read(size)
            assert len(row) == size
            yield row


def components(row):
    name_len = row[8]
    n_cigar, = struct.unpack_from("<H", row, 12)
    n_seq, = struct.unpack_from("<i", row, 16)
    name_end = 32 + name_len
    cigar_end = name_end + 4 * n_cigar
    seq_end = cigar_end + (n_seq + 1) // 2
    aux_start = seq_end + n_seq
    return {"name": row[32:name_end], "fixed_except_bin": row[:10] + row[12:32],
            "cigar": row[name_end:cigar_end], "sequence": row[cigar_end:seq_end], "quality": row[seq_end:aux_start],
            "auxiliary": row[aux_start:], "bin": row[10:12]}


def compare(expected, result):
    counts = Counter()
    sig = {key: hashlib.sha256() for key in ["direct_auxiliary", "packaged_auxiliary"]}
    for a, b in zip_longest(records(expected), records(result)):
        assert a is not None and b is not None, "Number of records differs"
        counts["records"] += 1
        ca, cb = components(a), components(b)
        sig["direct_auxiliary"].update(ca["auxiliary"])
        sig["packaged_auxiliary"].update(cb["auxiliary"])
        for k in ca:
            if ca[k] != cb[k]:
                counts[k + "_differences"] += 1
                raise ValueError(f"Record {counts['records']} differs for {k}: {ca[k][:100]!r} vs {cb[k][:100]!r}")
        if a == b:
            counts["full_BAM_record_bytes_identical"] += 1
    return {**counts, **{k + "_sha256": h.hexdigest() for k, h in sig.items()}}


def fixture(path):
    sam = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr1\tLN:100000"]
    number = 0

    def add(flag, cigar, seq, qual, tags, pos=None):
        nonlocal number
        number += 1
        mapped = not (flag & 4)
        fields = [f"record{number}", flag, "chr1" if mapped else "*", pos or (2345 if mapped else 0),
                  39 if mapped else 0, cigar, "chr1" if flag & 1 else "*", 2550 if flag & 1 else 0,
                  205 if flag & 1 else 0, seq, qual, *tags]
        sam.append("\t".join(map(str, fields)))

    # Five CIGARs cover M, I, D, N, S, H, P, = and X, an exact-cut boundary and crossing a BAM bin boundary.
    for cigar, length in [("10M", 10), ("4M1D3M", 7), ("2H2S2I2D2M3N2=2X1P3M", 13),
                          ("5M2D3M2P1H", 8), ("1H1S2=2N2X5M1I1H", 11)]:
        seq = "=ACMGRSVTWYHKDBN"[:length]
        qual = "".join(chr(33+i*5) for i in range(length))
        for flag in (0,16,99,147,256,2064,1040):
            for cut in range(length+1):
                tags = [f"as:i:{cut}", f"a3:i:{max(0,cut-1)}", "an:Z:adapter-A", "ah:i:1",
                        "NM:i:5", "MD:Z:4A5", "MC:Z:10M", "XY:H:FFAA", "AR:B:i,7,-3"]
                add(flag,cigar,seq,qual,tags,pos=16382)
    for flag in (4,20,77,141):
        for tagset in [[], ["ah:i:1"], ["as:i:0"], ["a3:i:4"], ["as:i:2","a3:i:4"], ["as:i:4","a3:i:2"],
                       ["as:i:3","as:i:2","a3:i:1","qs:Z:old","qq:Z:xyz"], ["as:f:3.7"]]:
            add(flag,"*","=ACMGRSV","*",tagset)
    sam.append("empty\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*")
    checked(["samtools","view","--no-PG","-b","-o",path,"-"],input=("\n".join(sam)+"\n").encode())
    return number+1

def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "upstream", "tagged", "direct", "out"):
        p.add_argument("--"+key, required=True, type=Path)
    a = p.parse_args()
    a.out.mkdir(exist_ok=False)
    controlled = a.out / "controlled.bam"
    expected_n = fixture(controlled)
    direct = a.out / "upstream-controlled.bam"
    with controlled.open("rb") as i, direct.open("wb") as o:
        checked([a.upstream, "verbose=0"], stdin=i, stdout=o)
    art = {"status":"PASS","jar_sha256":sha(a.jar),"source_commit":SOURCE,"release":VERSION,
           "verifier_sha256":sha(__file__),"original_executable_sha256":sha(a.upstream),"cases":{}}
    for name, inp, ref in (("controlled",controlled,direct),("measured-human",a.tagged,a.direct)):
        target = a.out / name
        with (a.out / (name+".log")).open("w") as log:
            checked(["java","-Xmx720m","-jar",a.jar,"biobambam2","clip","--bam",inp,"--out",target],
                    stdout=log,stderr=log)
        output = target / "clipped.bam"
        # The measured source is an unaligned BAM with no reference dictionary.
        qc_flags = ["-u"] if name == "measured-human" else []
        checked(["samtools","quickcheck",*qc_flags,"-v",output])
        comparison = compare(ref,output)
        assert comparison["full_BAM_record_bytes_identical"] == comparison["records"]
        if name == "controlled":
            assert comparison["records"] == expected_n
        else:
            assert comparison["records"] == 100000
        lines = (target/"clip-summary.tsv").read_text().splitlines()
        summary = {k:int(v) for k,v in (line.split("\t") for line in lines[1:])}
        assert summary["records"] == comparison["records"]
        if name == "controlled":
            assert all(summary[k] > 0 for k in ["reverse_records_clipped","mapped_records_clipped","skipped_short_remainder",
                                                "missing_qualities_clipped","clipped_existing_qs_or_qq","repeated_length_tags"])
        else:
            assert summary["records_clipped"] == 8092
        art["cases"][name] = {"source_bam_sha256":sha(inp),"original_bam_sha256":sha(ref),
                              "native_bam_sha256":sha(output),"comparison":comparison,"summary":summary}
    (a.out/"NATIVE-COMPARISON.json").write_text(json.dumps(art,indent=2)+"\n")


if __name__ == "__main__":
    main()
