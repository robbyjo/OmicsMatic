"""Run the unmodified ancIBD 0.5 sample-pair summary over the complete public segment release."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import importlib.util
import json
from pathlib import Path
import tarfile
import zipfile
from zlib import crc32

import pandas as pd

ARCHIVE = "ibd220.ibd.v54.1.pub.tsv.zip"
MEMBER = "ibd220.ibd.v54.1.pub.tsv"
SOURCE_SHA = "3a28d083197f39b2179c4cfeac5701958119778d756e4140ae6b281501ec281f"
N_SHARDS = 16


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run_shard(payload):
    directory, shard = payload
    source = directory / "ind_ibd_0_5.py"
    spec = importlib.util.spec_from_file_location("published_ancibd_0_5", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    part = directory / f"input-{shard:02}.tsv"
    out = directory / f"original-{shard:02}.tsv"
    frame = module.create_ind_ibd_df(ibd_data=str(part), min_cms=[8, 12, 16, 20],
                                     snp_cm=220, min_cm=6, sort_col=-1, output=False)
    frame.to_csv(out, sep="\t", index=False)
    return out


def generate(inputs, work, output, workers):
    archive = inputs / ARCHIVE
    release = inputs / "ancIBD-0.5.tar.gz"
    if sha(archive) != "a4f64b41690a7806aaab72767ab8de42f9728316f5546c5c3580b87d5e977c81" or sha(release) != SOURCE_SHA:
        raise ValueError("Original public release or software archive differs")
    work.mkdir(exist_ok=False, parents=True)
    with tarfile.open(release) as source:
        matches = [m for m in source.getmembers() if m.isfile() and m.name.endswith("/ancIBD/IO/ind_ibd.py")]
        if len(matches) != 1:
            raise ValueError("Unrecognized original source layout")
        (work / "ind_ibd_0_5.py").write_bytes(source.extractfile(matches[0]).read())
    writers = [(work / f"input-{i:02}.tsv").open("xb") for i in range(N_SHARDS)]
    rows = 0
    try:
        with zipfile.ZipFile(archive) as z, z.open(MEMBER) as stream, (work / MEMBER).open("xb") as full:
            header = stream.readline()
            columns = header.rstrip().split(b"\t")
            a, b = columns.index(b"iid1"), columns.index(b"iid2")
            full.write(header)
            for w in writers:
                w.write(header)
            for line in stream:
                cells = line.rstrip().split(b"\t")
                if len(cells) != len(columns):
                    raise ValueError("Unexpected field count in the original")
                # Every ordered pair stays in one partition, preserving its source row order and bytes.
                i = crc32(cells[a] + b"\0" + cells[b]) % N_SHARDS
                writers[i].write(line)
                full.write(line)
                rows += 1
    finally:
        for writer in writers:
            writer.close()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        paths = list(pool.map(run_shard, [(work, i) for i in range(N_SHARDS)]))
    frames = [pd.read_csv(p, sep="\t", dtype={"iid1": str, "iid2": str}, float_precision="round_trip") for p in paths]
    pairs = pd.concat(frames, ignore_index=True).sort_values(["iid1", "iid2"], kind="stable")
    if pairs.duplicated(["iid1", "iid2"]).any():
        raise ValueError("An ordered pair crosses partitions")
    output.mkdir(parents=True, exist_ok=True)
    final = output / "original-summaries.tsv.gz"
    pairs.to_csv(final, sep="\t", index=False, compression="gzip")
    return dict(software="ancIBD 0.5", source_sha256=SOURCE_SHA, original_segment_rows=rows,
                native_input_sha256=sha(work / MEMBER), ordered_pairs=len(pairs), thresholds_cm=[8,12,16,20],
                min_cm=6, min_snps_per_cm=220, ordered_pair_shards=N_SHARDS, original_summary_sha256=sha(final))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "work", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--workers", type=int, default=4, choices=range(1, N_SHARDS+1))
    args = p.parse_args()
    result = generate(args.inputs, args.work, args.output, args.workers)
    (args.output / "P078-ORIGINAL.json").write_text(json.dumps(result, indent=2) + "\n")
