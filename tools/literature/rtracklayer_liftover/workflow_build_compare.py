"""Check the final JAR against the earlier qualified range engine and the released GWAS vignette."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def members(archive):
    with zipfile.ZipFile(archive) as jar:
        values = {}
        for item in jar.infolist():
            if item.filename in values:
                raise ValueError("Duplicate archive member: " + item.filename)
            with jar.open(item) as stream:
                values[item.filename] = hashlib.file_digest(stream, "sha256").hexdigest()
    return values


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_table(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check(args):
    args.out.mkdir()
    prior, final = members(args.prior), members(args.final)
    added, removed = sorted(final.keys()-prior.keys()), sorted(prior.keys()-final.keys())
    changed = {name: {"before": prior[name], "after": final[name]} for name in sorted(prior.keys() & final.keys())
               if prior[name] != final[name]}
    if added or removed or set(changed) != {"org/jlinalg/cli/liftover-r/catalog.R"}:
        raise ValueError("Review the distribution differences: " + str((added, removed, changed)))
    archive = dict(members=len(final), added=added, removed=removed, changed=changed, identical_entries=len(final)-1)
    counts = table(args.vignette/"counts.tsv")
    original_inputs = table(args.vignette/"input.tsv")
    selected = sorted({0, 1, 2, 3, 4, 5, 6, 7, next(i for i,r in enumerate(counts) if r["mappings"]=="0")})
    input_rows = [original_inputs[i] for i in selected]
    new_rows = {str(i+1): str(j+1) for j,i in enumerate(selected)}
    mapped = [{**r, "input_row": new_rows[r["input_row"]]} for r in table(args.vignette/"expected.tsv")
              if r["input_row"] in new_rows]
    expected_counts = [{**counts[i], "input_row": str(j+1)} for j,i in enumerate(selected)]
    inputs = args.out/"catalog-sample.tsv"
    write_table(inputs, input_rows)
    smoke = {}
    for command in ["ranges", "ranges-original"]:
        dest = args.out/command
        cmd = ["java", "-jar", str(args.final), "liftover-r", command, "--input", str(inputs),
               "--chain", str(args.chain), "--out", str(dest)]
        if command == "ranges-original":
            cmd.extend(["--rscript", str(args.rscript), "--edition", "1.62.0"])
        with (args.out/(command+".log")).open("x") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        if table(dest/"ranges.tsv") != mapped or table(dest/"counts.tsv") != expected_counts:
            raise ValueError(command + " differs from the released vignette")
        smoke[command] = dict(input_rows=len(input_rows), output_rows=len(mapped), ranges_sha256=digest(dest/"ranges.tsv"),
                              counts_sha256=digest(dest/"counts.tsv"), matches_reference=True)
    build = dict(status="PASS", source_commit=args.source_commit, jar_sha256=digest(args.final),
                 jar_bytes=args.final.stat().st_size, prior_jar_sha256=digest(args.prior),
                 prior_source_commit=args.prior_commit, archive_comparison=archive, range_smoke=smoke)
    (args.out/"distribution.json").write_text(json.dumps(build, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("prior","final","vignette","chain","rscript","out"):
        parser.add_argument("--"+key, type=lambda s: Path(s).resolve(), required=True)
    parser.add_argument("--source-commit", required=True)
    parser.add_argument("--prior-commit", required=True)
    check(parser.parse_args())
