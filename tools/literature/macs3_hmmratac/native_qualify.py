"""Compare native saved-model inference with the actual candidates decoded by MACS3 3.0.3."""
import argparse
from contextlib import ExitStack
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import runpy
import subprocess
import sys
from unittest.mock import patch


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def capture(args):
    from MACS3.Commands import hmmratac_cmd as caller
    score = caller.save_accessible_regions
    extract = caller.extract_signals_from_regions
    predict = caller.hmm_predict
    out = args.out
    out.mkdir()
    model = json.loads(args.model.read_bytes())
    order = [model[k] for k in ("i_open_region", "i_nucleosomal_region", "i_background_region")]
    batch = []
    with ExitStack() as stack:
        bins, lengths, posterior, fold = [stack.enter_context((out / name).open("w")) for name in
            ("candidate.tsv", "lengths.txt", "original-posteriors.tsv", "fold-change.bdg")]
        posterior.write("chrom\tstart\tend\topen\tnuc\tbg\n")

        def signals(*values, **kwargs):
            if batch:
                raise ValueError("Unconsumed extraction before next model prediction")
            result = extract(*values, **kwargs)
            coords, signal, sizes = result
            if len(coords) != len(signal) or sum(sizes) != len(signal):
                raise ValueError("Candidate signal count disagrees with the sequence lengths")
            batch.extend(coords)
            for (chrom,end), vector in zip(coords, signal):
                bins.write(f"{chrom.decode()}\t{end}\t" + "\t".join(str(float(v)) for v in vector) + "\n")
            for n in sizes:
                lengths.write(f"{n}\n")
            return result

        def probabilities(*values, **kwargs):
            result = predict(*values, **kwargs)
            if len(result) != len(batch):
                raise ValueError("Missing coordinates for predictions")
            for (chrom, end), values in zip(batch, result):
                posterior.write(f"{chrom.decode()}\t{end-model['hmm_binsize']}\t{end}\t" +
                                "\t".join(f"{values[i]:.6f}" for i in order) + "\n")
            batch.clear()
            return result

        def peaks(path, writer, minimum, track):
            for chrom in sorted(track.get_chr_names()):
                ends, values = track.get_data_by_chr(chrom)
                start = 0
                for end, value in zip(ends, values):
                    if end > start:
                        fold.write(f"{chrom.decode()}\t{start}\t{end}\t{float(value):.9g}\n")
                    start = end
            return score(path, writer, minimum, track)

        for name, wrapper in [("extract_signals_from_regions", signals), ("hmm_predict", probabilities),
                              ("save_accessible_regions", peaks)]:
            stack.enter_context(patch.object(caller, name, wrapper))
        argv = [str(args.macs3), "hmmratac", "--input", str(args.input), "--format", args.format,
                "--name", "run", "--outdir", str(out), "--model", str(args.model),
                "--hmm-type", model.get("hmm_type", "gaussian"), "--save-states"]
        if args.no_fragem:
            argv.append("--no-fragem")
        stack.enter_context(patch.object(sys, "argv", argv))
        try:
            runpy.run_path(str(args.macs3), run_name="__main__")
        except SystemExit as ex:
            if ex.code not in (0, None):
                raise
        if batch:
            raise ValueError("Unconsumed candidate bins")
    peaks_file = out / "run_accessible_regions.narrowPeak"
    if digest(peaks_file) != digest(args.original):
        raise ValueError("Capture changed the independently computed original peaks")
    print("Original peaks identical to the independent run", digest(peaks_file))


def compare(args):
    path = args.capture
    subprocess.run(["java", "-Xmx2g", "-jar", args.jar, "macs3", "hmmratac-decode", "--model", args.model,
           "--bins", path/"candidate.tsv", "--lengths", path/"lengths.txt",
           "--fold-change", path/"fold-change.bdg", "--out", args.out], check=True)
    files = [("posteriors.tsv", "original-posteriors.tsv"), ("states.bed", "run_states.bed"),
             ("accessible_regions.narrowPeak", "run_accessible_regions.narrowPeak")]
    status = {}
    for native, original in files:
        got, expected = args.out/native, path/original
        with got.open("rb") as a, expected.open("rb") as b:
            rows, mismatches, first = 0, 0, None
            for row, (x, y) in enumerate(zip_longest(a,b), 1):
                rows += 1
                if x != y:
                    mismatches += 1
                    if first is None:
                        first = dict(row=row, native=(x or b"").decode().strip(), original=(y or b"").decode().strip())
        status[native] = dict(rows=rows, differing_rows=mismatches, first_difference=first,
                              native_sha256=digest(got), original_sha256=digest(expected))
    with (path/"lengths.txt").open() as file:
        regions = sum(1 for _ in file)
    result = dict(status="PASS" if all(v["differing_rows"] == 0 for v in status.values()) else "DIFFERENCES",
                  files=status, sequences=regions, candidate_bins=status["posteriors.tsv"]["rows"]-1,
                  candidate_bin_sha256=digest(path/"candidate.tsv"), model_sha256=digest(args.model),
                  jar_sha256=digest(args.jar), independent_direct_peak_sha256=digest(args.original))
    (args.out/"comparison.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result))
    return int(result["status"] != "PASS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation",required=True)
    for mode in ("capture","compare"):
        op = sub.add_parser(mode)
        for key in ("model","original","out"):
            op.add_argument("--"+key,type=Path,required=True)
        if mode == "capture":
            op.add_argument("--macs3",type=Path,required=True)
            op.add_argument("--input",type=Path,required=True)
            op.add_argument("--format",choices=["BAMPE","BEDPE"],required=True)
            op.add_argument("--no-fragem",action="store_true")
        else:
            op.add_argument("--jar",type=Path,required=True)
            op.add_argument("--capture",type=Path,required=True)
    args = parser.parse_args()
    return capture(args) if args.operation == "capture" else compare(args)


if __name__ == "__main__":
    raise SystemExit(main())
