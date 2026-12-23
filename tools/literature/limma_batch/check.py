"""Cross-check native limma batch removal with the pinned R sources and public input files."""
import argparse
import contextlib
import csv
import hashlib
import json
import shutil
import subprocess
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
PINS = REPO / "docs/literature/limma-batch/REFERENCES.json"
FIXTURE = REPO / "examples/limma-workflows/BATCH"
CASES = ("radial", "glia", "pooled", "airway", "fixture", "crossed", "legacy", "current", "robust", "weighted")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(path, pin):
    if sha(path) != pin["sha256"] or path.stat().st_size != pin["bytes"]:
        raise ValueError(f"Wrong input file or version: {path}")


def unpack(archive, pin, filenames, target):
    verify(archive, pin)
    with tarfile.open(archive, "r:gz") as reader:
        for item, output, checksum in filenames:
            entry = reader.getmember(item)
            if not entry.isfile():
                raise ValueError(item)
            with reader.extractfile(entry) as stream:
                data = stream.read()
            if hashlib.sha256(data).hexdigest() != checksum:
                raise ValueError(item)
            (target / output).write_bytes(data)


def prepare(dataset, pins, out, rscript):
    """Assemble counts independently. tximport must agree on every named cell."""
    roster = pins["roster"]
    columns = ("sample_id", "library", "donor", "cell_type")
    with (out / "roster.tsv").open("w", newline="", encoding="ascii") as stream:
        writer = csv.DictWriter(stream, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(roster["rows"])
    verify(out / "roster.tsv", roster["roster"])
    ids = [row["sample_id"] for row in roster["rows"]]
    ds = out / "ds"
    ds.mkdir()
    raw = out / "dataset" / "rna"
    raw.mkdir(parents=True)
    with contextlib.ExitStack() as files, (ds / "counts.tsv").open("w", newline="", encoding="utf-8") as stream:
        readers = []
        for name in ids:
            relative = f"rna/{name}.tsv"
            source = dataset / relative
            verify(source, pins["inputs"][relative])
            dest = raw / source.name
            shutil.copyfile(source, dest)
            verify(dest, pins["inputs"][relative])
            readers.append(csv.DictReader(files.enter_context(dest.open(encoding="utf-8")), delimiter="\t"))
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", *ids])
        for row in zip(*readers, strict=True):
            genes = {r["gene_id"] for r in row}
            if len(genes) != 1:
                raise ValueError("Inconsistent gene order in 4DN files")
            writer.writerow([genes.pop(), *(float(r["expected_count"]) for r in row)])
    subprocess.run([rscript, "--vanilla", HERE / "prepare.R", raw.parent, out / "P046.tsv"], check=True, cwd=out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    dataset = args.dataset.resolve()
    jar = args.jar.resolve(strict=True)
    pins = json.loads(PINS.read_text(encoding="utf-8"))
    airway = pins["airway"]
    unpack(dataset / "airway_1.32.0.tar.gz", airway, [
        (key, Path(key).name, airway["members"][key]["sha256"])
        for key in ("airway/data/airway.RData", "airway/inst/extdata/sample_table.csv")
    ], out)
    old = pins["limma"]["3.46.0"]
    unpack(dataset / "limma_3.46.0.tar.gz", old,
           [(old["member"], "limma-3.46.0.R", old["member_sha256"])], out)
    prepare(dataset, pins, out, args.rscript)

    def reference(operation):
        subprocess.run([args.rscript, "--vanilla", HERE / "reference.R", operation, out, FIXTURE],
                       check=True, cwd=out)

    reference("create")
    tables = {}
    for case in CASES:
        path = out / case
        cmd = [args.java, "-jar", jar, "limma-tools", "remove-batch", "--out", "out"]
        for entry in sorted(path.glob("*.tsv")):
            cmd.extend(["--" + entry.stem, entry.name])
        if case in ("radial", "glia", "pooled", "legacy"):
            cmd.extend(["--edition", "3.46.0"])
        if case in ("robust", "weighted"):
            cmd.extend(["--method", "robust"])
        subprocess.run(cmd, cwd=path, check=True)
        if case == "pooled" and "rank-deficient" not in (path / "out/WARNINGS.md").read_text():
            raise ValueError("Missing pooled fit warning")
        tables[case] = {p.name: sha(p) for p in sorted((path / "out").glob("*.tsv"))}
    if tables["legacy"]["adjusted.tsv"] == tables["current"]["adjusted.tsv"]:
        raise ValueError("Covariate centering control failed")
    reference("compare")
    with (out / "comparison.tsv").open() as stream:
        cases = {r["case"]: {k: float(v) if k.startswith("max_") else int(v)
                             for k, v in r.items() if k != "case"}
                 for r in csv.DictReader(stream, delimiter="\t")}
    if list(cases) != list(CASES):
        raise ValueError("Incomplete comparison")
    report = dict(jar_sha256=sha(jar), cases=cases, tables=tables, reference_sha256=sha(PINS),
                  verifier_sha256=sha(Path(__file__)), rlog_sha256=sha(out / "P046.tsv"),
                  prepare_sha256=sha(HERE / "prepare.R"), reference_script_sha256=sha(HERE / "reference.R"))
    (out / "checked.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
