"""Compare complete OmicsMatic and UCSC merges on two GEO mm10 conditions."""
import argparse
import bisect
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import random
import subprocess

from study_inputs import CONDITIONS, names

UCSC_SHA256 = "668cf4df8e99373e643c966086ef75953fa7b79bc079396a5cd738c61c67570c"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def execute(args, key):
    kind = args.mode
    folder = args.stage / key
    folder.mkdir(exist_ok=True)
    paths = [args.stage / "inputs" / f for f in names(key)]
    out = folder / (kind + ".bedGraph")
    tmp = folder / (kind + ".incomplete.bedGraph")
    if out.exists() or tmp.exists():
        raise FileExistsError("Keep existing or interrupted output in " + str(folder))
    if kind == "original":
        if sha(args.ucsc) != UCSC_SHA256:
            raise ValueError("Provide the verified UCSC v479 executable")
        cmd = [args.ucsc, *paths, tmp]
    else:
        if not args.jar_sha256 or sha(args.jar) != args.jar_sha256:
            raise ValueError("Provide the SHA-256 verified OmicsMatic package")
        cmd = [args.java, "-Xmx2g", "-jar", args.jar, "bigwig-merge",
               "--input", paths[0], "--input", paths[1], "--out", tmp]
    with (folder / (kind + ".log")).open("xb") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=dict(os.environ, LC_ALL="C"), check=True)
    tmp.rename(out)
    print(out, out.stat().st_size, flush=True)


def source_probes(tracks, chromosomes):
    rng = random.Random(262520)
    expected = {}
    classes = Counter()
    for chrom, length in chromosomes.items():
        points = {0, length - 1}
        for _ in range(64):
            pos = rng.randrange(length)
            points.add(pos)
            for track in tracks:
                for start, end, _ in (track.intervals(chrom, pos, min(length, pos + 4096)) or ())[:2]:
                    points.update(q for q in (start - 1, start, end - 1, end) if 0 <= q < length)
        coords = sorted(points)
        rows = {}
        for q in coords:
            vals = [track.values(chrom, q, q + 1)[0] for track in tracks]
            present = [v for v in vals if not math.isnan(v)]
            value = sum(present, 0.0)
            classes[str(len(present)) + "_stored_inputs"] += 1
            classes["above_threshold" if value > 0 else "suppressed"] += 1
            rows[q] = format(value, ".6g") if value > 0 else None
        expected[chrom] = (coords, rows)
    return expected, classes


def check_bedgraph(path, probes, chromosomes):
    seen = set()
    previous = None
    bases = intervals = probe_hits = 0
    with path.open("rb") as f:
        for line in f:
            chrom_raw, start, end, val = line.split()
            if chrom_raw != previous:
                chrom = chrom_raw.decode("ascii")
                if chrom in seen or chrom not in chromosomes:
                    raise ValueError(("Unexpected chromosome group", chrom))
                seen.add(chrom)
                previous = chrom_raw
                coords, rows = probes[chrom]
                last = pointer = 0
            start, end = int(start), int(end)
            if not last <= start < end <= chromosomes[chrom]:
                raise ValueError(("Unexpected coordinates", chrom, start, end, last))
            last = end
            if pointer < len(coords) and coords[pointer] < end:
                pointer = bisect.bisect_left(coords, start, lo=pointer)
                while pointer < len(coords) and coords[pointer] < end:
                    pos = coords[pointer]
                    if rows[pos] != val.decode("ascii"):
                        raise ValueError(("Independent source check failed", chrom, pos, rows[pos], val))
                    probe_hits += 1
                    pointer += 1
            intervals += 1
            bases += end - start
    return intervals, bases, len(seen), probe_hits


def compare(args, key, refs):
    import pyBigWig
    original = args.stage / key / "original.bedGraph"
    native = args.stage / key / "native.bedGraph"
    original_hash, native_hash = sha(original), sha(native)
    if original.stat().st_size != native.stat().st_size or original_hash != native_hash:
        raise ValueError("Full outputs differ for " + key)
    files = names(key)
    paths = [args.stage / "inputs" / file for file in files]
    known = {row["file"]:row for row in refs["references"]}
    for path in paths:
        if sha(path) != known[path.name]["sha256"]:
            raise ValueError("Study input changed: " + path.name)
    with pyBigWig.open(str(paths[0])) as first, pyBigWig.open(str(paths[1])) as second:
        chroms = first.chroms()
        assert chroms == second.chroms() and len(chroms) == 22
        sizes = args.stage / "mm10.chrom.sizes"
        if sha(sizes) != "55463d59f400b2c8260d100f4b521800ee773fa9711fe3f6dad9c7887db2574f":
            raise ValueError("Provide the pinned UCSC mm10 sizes")
        ucsc_sizes = {k:int(v) for k,v in (row.split() for row in sizes.read_text().splitlines())}
        deltas = {k:length-ucsc_sizes[k] for k,length in chroms.items()}
        assert all(d == (0 if k == "chrM" else 1) for k,d in deltas.items())
        probes, classes = source_probes([first, second], chroms)
        headers = [t.header() for t in (first, second)]
        intervals, bases, groups, hits = check_bedgraph(original, probes, chroms)
    if hits != classes["above_threshold"] or min(hits, classes["suppressed"], classes["2_stored_inputs"], intervals) == 0:
        raise ValueError("Probe coverage or source agreement failed")
    return dict(condition=key, files=files, originalSha256=original_hash, nativeSha256=native_hash,
                outputBytes=native.stat().st_size, intervals=intervals, bases=bases, outputChromosomes=groups,
                sourceChromosomes=len(chroms), chromosomeLengths=chroms, sourceMinusUcscLength=deltas, probeBases=classes["above_threshold"]+classes["suppressed"],
                probeCategories=dict(classes), sourceHeaders=headers)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["original","native","compare"])
    p.add_argument("stage",type=Path)
    p.add_argument("--condition",choices=tuple(CONDITIONS))
    p.add_argument("--ucsc",type=Path)
    p.add_argument("--jar",type=Path)
    p.add_argument("--jar-sha256")
    p.add_argument("--java",default="java")
    args=p.parse_args()
    if args.mode != "compare":
        for key in ([args.condition] if args.condition else CONDITIONS):
            execute(args,key)
        return
    if sha(args.jar) != args.jar_sha256 or sha(args.ucsc) != UCSC_SHA256:
        raise ValueError("Runtime fingerprint differs")
    refs=json.loads((args.stage/"inputs/references.json").read_bytes())
    assert refs["status"]=="PASS" and len(refs["references"])==5
    cases=[compare(args,key,refs) for key in CONDITIONS]
    receipt=dict(status="passed",cases=cases,series="GSE262520",assembly="mm10",jarSha256=args.jar_sha256,
                 ucscSha256=UCSC_SHA256,ucscRelease="v479",arguments="default sum, strict threshold zero",
                 scope="Re-merging the two deposited strand tracks checks numerical behavior. The historical study command, exact inputs and per-replicate scaling remain unspecified.")
    with (args.stage/"comparison.json").open("x") as f:
        json.dump(receipt,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
