"""Materialize the P046 paper's four ordered cCRE BED3 inputs from the locked public browser tracks."""
import argparse
import gzip
import json
from pathlib import Path
import tempfile

from compare_p046_figure import digest, GROUPS, REPORTED_TOTALS


def prepare(source, output, lock):
    if output.exists():
        raise ValueError("Select a new output directory")
    sources = json.loads(lock.read_bytes())["files"]
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        stage = Path(temporary) / "beds"
        stage.mkdir()
        for group, expected_rows in zip(GROUPS, REPORTED_TOTALS):
            name = group + ".cCRE.browser.sort.bed.gz"
            path = source / name
            if path.stat().st_size != sources[name]["bytes"] or digest(path) != sources[name]["sha256"]:
                raise ValueError(f"{name} differs from the released browser source")
            count = 0
            with gzip.open(path, "rb") as bed, (stage / (group+".Both.peak.bed")).open("xb") as out:
                for line in bed:
                    chrom, start, end, color = line.rstrip(b"\r\n").split(b"\t")
                    if not color.startswith(b"#") or not start.isdigit() or not end.isdigit() or int(end) <= int(start):
                        raise ValueError(f"Unexpected cCRE browser record in {name}")
                    out.write(b"\t".join((chrom, start, end)) + b"\n")
                    count += 1
            if count != expected_rows:
                raise ValueError(f"{name} has {count} records, expected {expected_rows}")
        output.mkdir()
        for child in stage.iterdir():
            child.rename(output / child.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--lock", type=Path, default=Path(__file__).resolve().parent
                        / "../../../docs/literature/intervene/P046-REFERENCE-LOCK.json")
    args = parser.parse_args()
    try:
        prepare(args.inputs, args.out, args.lock)
    except (FileNotFoundError, PermissionError) as error:
        parser.exit(3, f"SKIP3. Restore the public references and supply a writable parent directory. {error}\n")
    except (KeyError, ValueError, OSError, EOFError) as error:
        parser.exit(2, f"FAIL2. Check the reference files and use a new output path. {error}\n")
