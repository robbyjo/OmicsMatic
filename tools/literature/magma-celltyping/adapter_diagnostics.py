"""Check packaged MAGMA.Celltyping diagnostics and prepared-input results using original public examples."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def gsa(path):
    with path.open() as stream:
        words = [line.split() for line in stream if line.strip() and not line.lstrip().startswith("#")]
    head, *body = words
    return {r["VARIABLE"]: [float(r[k]) for k in ("BETA", "BETA_STD", "SE", "P")]
            for r in (dict(zip(head, cells, strict=True)) for cells in body) if r["TYPE"] == "SET"}


def run(opt):
    folder = opt.scratch.resolve()
    folder.mkdir()
    # Exercise normal user locations whose names contain spaces.
    refs = folder / "original gene files"
    refs.mkdir()
    paths = {"genes-raw": opt.raw, "genes-out": opt.genes, "ctd": opt.ctd}
    inputs = {}
    for key, file in paths.items():
        dest = refs / key
        dest.symlink_to(file.resolve())
        inputs[key] = str(dest)
    fake = folder / "invalid.rds"
    fake.write_text("not an RDS file\n")
    empty = folder / "empty.genes.raw"
    empty.touch()
    missing_lib = folder / "missing-lib"
    cases = {}

    def check(name, code, phrase, *, partial=False, **changes):
        dest = folder / name
        args = dict(inputs, **{"runtime-dir": str(opt.runtime.resolve()), "out": str(dest)})
        args.update(changes)
        command = [opt.java, "-jar", str(opt.jar.resolve()), "magma-celltyping", "run"]
        for key, value in args.items():
            command.extend(["--" + key, str(value)])
        proc = subprocess.run(command, capture_output=True, text=True, timeout=900)
        if not (dest / "analysis-status.json").is_file():
            raise RuntimeError(f"{name}: {proc.returncode}, {proc.stderr}")
        status = json.loads((dest / "analysis-status.json").read_bytes())
        assert proc.returncode == status["exit_code"] == code, (name, status, proc.stderr)
        if code:
            warnings = (dest / "WARNINGS.md").read_text()
            assert phrase in warnings and warnings.strip() in proc.stderr, (name, warnings)
            assert not (dest / "results.tsv").exists() and not (dest / "original").exists()
            assert (dest / "diagnostic-original").exists() == partial
        cases[name] = dict(exit_code=code, status=status["status"], actionable_warning=bool(code), retained_partial_tree=partial)
        return dest

    check("missing-ctd", 3, "SKIP3", ctd=folder / "missing.rds")
    check("missing-raw", 3, "SKIP3", **{"genes-raw": folder / "absent-raw"})
    check("missing-runtime", 3, "SKIP3", magma=folder / "no-magma")
    check("missing-rscript", 3, "Unable to run Rscript", rscript=folder / "no-rscript")
    check("missing-library", 3, "R package library", **{"r-library": missing_lib})
    check("empty-raw", 2, "Expected a nonempty regular file", **{"genes-raw": empty})
    check("unknown-mode", 2, "linear, top-decile or both", mode="conditional")
    check("invalid-species", 2, "human or mouse", **{"ctd-species": "other"})
    check("prepared-mouse", 2, "requires human-mapped matrices", **{"ctd-species": "mouse", "prepared-ctd": "true"})
    check("no-level", 2, "Original R workflow exited", level=99)
    check("invalid-rds", 2, "Original R workflow exited", ctd=fake)

    prepared = folder / "prepared.rds"
    env = dict(os.environ, R_LIBS_USER=str(opt.runtime.resolve() / "Rlib"), TMPDIR="/tmp")
    code = ('args <- commandArgs(TRUE); data <- readRDS(args[1])[1]; '
            'data <- MAGMA.Celltyping::prepare_quantile_groups(data,input_species="human",output_species="human",'
            'standardise=TRUE,numberOfBins=40); saveRDS(data,args[2])')
    subprocess.run([opt.rscript, "--vanilla", "-e", code, str(opt.ctd.resolve()), str(prepared)], check=True, env=env,
                   stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
    result = check("top-decile-prepared", 0, "", ctd=prepared, mode="top-decile", **{"prepared-ctd": "true"})
    with (result / "results.tsv").open() as stream:
        actual = {row["Celltype"]: [float(row[k]) for k in ("BETA", "BETA_STD", "SE", "P")]
                  for row in csv.DictReader(stream, delimiter="\t")}
    expected = gsa(opt.direct_top)
    assert actual == expected and len(actual) == 6
    cases["top-decile-prepared"].update(rows=len(actual), exact_fields=["BETA", "BETA_STD", "SE", "P"],
                                        direct_gsa_sha256=digest(opt.direct_top))
    return dict(status="PASS", jar_sha256=digest(opt.jar), source_package="2.0.15", cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for option in ("scratch", "jar", "runtime", "ctd", "raw", "genes", "direct-top", "report"):
        p.add_argument("--" + option, type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", default="Rscript")
    opts = p.parse_args()
    opts.report.write_text(json.dumps(run(opts), indent=2) + "\n")
