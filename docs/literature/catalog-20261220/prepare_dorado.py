# SPDX-License-Identifier: GPL-3.0-or-later
"""Select original signals in file order from an extracted P110 POD5.

Requires Python 3.11 or newer and pod5. This script does not download data.
The file UUID of a rewritten POD5 can change. Compare signal_sha256, which
includes per-read metadata, order and each original signed 16-bit ADC sample.
"""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import tempfile

import pod5


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def signature(records):
    digest = hashlib.sha256()
    total = 0
    runs = set()
    for read in records:
        run = read.run_info
        if run.sample_rate != 5000:
            raise ValueError("Expected 5 kHz raw signal in this R10.4.1 control")
        runs.add((run.flow_cell_product_code, run.sequencing_kit, run.sample_rate))
        signal = read.signal.astype("<i2", copy=False)
        meta = [str(read.read_id), run.acquisition_id, run.sample_rate,
                run.flow_cell_product_code, run.sequencing_kit,
                read.pore.channel, read.pore.well, read.pore.pore_type, read.read_number,
                read.start_sample, read.calibration.offset, read.calibration.scale,
                read.end_reason.reason.name, read.end_reason.forced, len(signal)]
        digest.update(json.dumps(meta, allow_nan=False, separators=(",", ":")).encode() + b"\n")
        digest.update(signal.tobytes())
        total += len(signal)
    return dict(signal_sha256=digest.hexdigest(), signal_samples=total, reads=len(records),
                chemistry=[list(entry) for entry in sorted(runs)])


def prepare(source, output, count):
    if count <= 0:
        raise ValueError("Choose a positive read count")
    if output.exists() or output.suffix != ".pod5":
        raise ValueError("Choose an unused .pod5 path")
    before = source.stat()
    with pod5.Reader(source) as reader:
        selected = list(itertools.islice(reader.reads(), count))
        if len(selected) != count:
            raise ValueError("Not enough reads in the input")
        summary = signature(selected)
        summary["source_reads"] = reader.num_reads
        summary["source_bytes"] = before.st_size
        summary["source_sha256"] = sha(source)
        with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
            result = Path(tmp) / "control.pod5"
            with pod5.Writer(result) as writer:
                writer.add_reads([record.to_read() for record in selected])
            with pod5.Reader(result) as check:
                verified = signature(list(check.reads()))
            if any(summary[key] != value for key, value in verified.items()):
                raise ValueError("Control signal or metadata changed on readback")
            after = source.stat()
            if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                raise ValueError("Input changed during extraction")
            summary.update(pod5_version=pod5.__version__, control_bytes=result.stat().st_size,
                           control_sha256=sha(result), selection="first reads in file order")
            os.link(result, output)  # Publish a complete file without replacing an existing path.
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--count", type=int, default=12)
    args = parser.parse_args()
    print(json.dumps(prepare(args.input, args.out, args.count), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
