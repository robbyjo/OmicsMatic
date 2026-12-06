"""Copy coordinate-limited records from publicly indexed original study BAMs.

The source BAI, byte ranges and constituent BGZF blocks retain their original
coordinates. A temporary sparse file allows local HTSlib to read the requested
loci. Only verified aligned subsets and private provenance survive each extraction.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from hashlib import md5, sha256
import io
import json
from pathlib import Path
import re
import struct
import subprocess
from tempfile import TemporaryDirectory
import time
from urllib.request import Request, urlopen
import zlib

from openpyxl import load_workbook

WINDOW = ("22", 35000000, 35200000)


def request(url, size, bounds=None):
    headers = {} if bounds is None else {"Range": "bytes=%d-%d" % bounds}
    for attempt in range(9):
        try:
            with urlopen(Request(url, headers=headers), timeout=70) as response:
                if bounds is not None:
                    assert response.status == 206
                    assert response.headers["Content-Range"] == "bytes %d-%d/%d" % (*bounds, size)
                expected = size if bounds is None else bounds[1] - bounds[0] + 1
                data = response.read(expected + 1)
                assert len(data) == expected
                return data
        except (OSError, AssertionError) as exc:
            if attempt == 8:
                raise RuntimeError(f"Unable to read {url} at {bounds}") from exc
            time.sleep(min(5, attempt + 1))


def bai_bins(start, end):
    bins = {0}
    for shift, offset in [(26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)]:
        bins.update(range(offset + (start >> shift), offset + ((end - 1) >> shift) + 1))
    return bins


def chunks(index, regions):
    stream = io.BytesIO(index)
    assert stream.read(4) == b"BAI\1"
    integer = lambda: struct.unpack("<i", stream.read(4))[0]
    intervals = []
    for ref_id in range(integer()):
        index_bins = {}
        for _ in range(integer()):
            number = struct.unpack("<I", stream.read(4))[0]
            count = integer()
            pairs = list(struct.iter_unpack("<QQ", stream.read(16 * count)))
            if number != 37450:
                index_bins[number] = pairs
        count = integer()
        linear = [x[0] for x in struct.iter_unpack("<Q", stream.read(8 * count))]
        for start, end in regions.get(ref_id, []):
            minimum = linear[start >> 14] if start >> 14 < len(linear) else 0
            for number in bai_bins(start, end):
                for begin, stop in index_bins.get(number, []):
                    if stop > minimum:
                        intervals.append((max(begin, minimum) >> 16, (stop >> 16) + 131071))
    return intervals


def bam_names(data):
    raw = b""
    while data:
        block = zlib.decompressobj(31)
        raw += block.decompress(data)
        data = block.unused_data
    reader = io.BytesIO(raw)
    assert reader.read(4) == b"BAM\1"
    integer = lambda: struct.unpack("<i", reader.read(4))[0]
    reader.read(integer())
    names = []
    for _ in range(integer()):
        names.append(reader.read(integer()).rstrip(b"\0").decode())
        integer()
    return names


def region_lists(source):
    w = load_workbook(source / "P025-table6.xlsx", read_only=True, data_only=True)
    p025 = [(str(int(r[1])) if isinstance(r[1], (int, float)) else str(r[1]),
             int(r[2]) - 1, int(r[2])) for r in w.worksheets[1].values if isinstance(r[2], (int, float))]
    w.close()
    w = load_workbook(source / "P045-table.xlsx", read_only=True, data_only=True)
    p045 = []
    for row in list(w.worksheets[6].values)[1:]:
        if re.fullmatch(r"\d+", str(row[3])):
            p045.append((str(row[2]), int(row[3]) - 1, int(row[3])))
    w.close()
    assert len(p025) == 43 and len(p045) == 14
    return {"P025": p025, "P045": p045}


def extract(record, study, intervals, dest, scratch):
    run = record["run_accession"]
    new = dest / run
    if (new / "ranges.json").is_file():
        previous = json.loads((new / "ranges.json").read_bytes())
        assert sha256((new / "selected.bam").read_bytes()).hexdigest() == previous["selected_bam_sha256"]
        return
    sources = {}
    for link, size, digest in zip(*(record[k].split(";") for k in ("submitted_ftp", "submitted_bytes", "submitted_md5"))):
        sources[link.rsplit(".", 1)[-1]] = ("https://" + link, int(size), digest)
    url, size, _ = sources["bam"]
    index_url, index_size, checksum = sources["bai"]
    new.mkdir(mode=0o700, exist_ok=True)
    index_file = new / "source.bai"
    if not index_file.exists():
        data = request(index_url, index_size)
        assert md5(data).hexdigest() == checksum
        index_file.write_bytes(data)
    index = index_file.read_bytes()
    assert len(index) == index_size and md5(index).hexdigest() == checksum
    header = request(url, size, (0, 262143))
    names = bam_names(header)
    numeric = {}
    for chrom, start, end in intervals:
        numeric.setdefault(names.index(chrom), []).append((start, end))
    spans = []
    for begin, end in sorted(chunks(index, numeric) + [(0, len(header) - 1), (size - 65536, size - 1)]):
        end = min(end, size - 1)
        if spans and begin <= spans[-1][1] + 262144:
            spans[-1] = (spans[-1][0], max(spans[-1][1], end))
        else:
            spans.append((begin, end))
    assert sum(e - s + 1 for s, e in spans) < 160 * 2**20, (run, spans)
    results = []
    with TemporaryDirectory(prefix=run + "-", dir=scratch) as tmp:
        staging = Path(tmp)
        partial = staging / "ranged.bam"
        with partial.open("w+b") as out:
            out.truncate(size)
            def fetch(span):
                start, stop = span
                data = request(url, size, span)
                return start, stop, data
            with ThreadPoolExecutor(max_workers=4) as pool:
                for start, stop, data in pool.map(fetch, spans):
                    out.seek(start)
                    out.write(data)
                    results.append([start, stop, sha256(data).hexdigest()])
        bed = new / "intervals.bed"
        bed.write_text("".join("%s\t%d\t%d\n" % r for r in sorted(set(intervals))))
        result = staging / "selected.bam"
        subprocess.run(["samtools", "view", "--no-PG", "-b", "-M", "-L", bed, "-o", result,
                        "-X", partial, index_file], check=True)
        subprocess.run(["samtools", "quickcheck", result], check=True)
        reads = int(subprocess.check_output(["samtools", "view", "-c", result], text=True))
        assert reads > 0
        result.replace(new / "selected.bam")
        subprocess.run(["samtools", "index", new / "selected.bam"], check=True)
    info = dict(study=study, source_run=run, original_url=url, original_bytes=size, full_source_bam_md5=sources["bam"][2],
                index_url=index_url, index_bytes=index_size, verified_full_index_md5=checksum, byte_ranges=results,
                downloaded_BAM_bytes=sum(e-s+1 for s,e in spans), reads=reads,
                selected_bam_sha256=sha256((new / "selected.bam").read_bytes()).hexdigest())
    (new / "ranges.json").write_text(json.dumps(info, indent=2) + "\n")
    print(run, reads, info["downloaded_BAM_bytes"], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "out", "scratch"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--run", action="append", help="Select a named public run; repeat for a subset.")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True, mode=0o700)
    args.scratch.mkdir(parents=True, exist_ok=True, mode=0o700)
    sites = region_lists(args.source)
    todo = []
    for study in sites:
        with (args.source / (study + "-runs.tsv")).open() as st:
            for r in csv.DictReader(st, delimiter="\t"):
                alias = r["sample_alias"]
                basename = r["submitted_ftp"].split(";")[0].rsplit("/", 1)[-1]
                if study == "P025" and not (alias.split(".")[0] in {"ZKU002", "RNI013"} and re.search(r"_(HiSeq|NextSeq|NovaSeq)\.bam$", basename)):
                    continue
                intervals = sites[study] + ([WINDOW] if study == "P025" or alias == "flo001" else [])
                todo.append((r, study, intervals, args.out, args.scratch))
    assert len(todo) == 15
    if args.run:
        todo = [a for a in todo if a[0]["run_accession"] in args.run]
        assert len(todo) == len(set(args.run))
    errors = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(extract, *a): a[0]["run_accession"] for a in todo}
        for completed in as_completed(futures):
            try:
                completed.result()
            except Exception as error:
                errors.append((futures[completed], repr(error)))
                print("FAILED", *errors[-1], flush=True)
    if errors:
        raise RuntimeError(errors)


if __name__ == "__main__":
    main()
