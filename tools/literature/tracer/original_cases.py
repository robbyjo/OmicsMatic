"""Run the released Tracer analysis classes on unmodified public tutorial data."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
from pathlib import Path
import subprocess


RELEASES = ("1.7.0", "1.7.1", "1.7.2")
SHORT = "historical_primate-mtDNA.log"
LONG = "historical_primate-mtDNA_long.log"
UPDATED = "updated_primate-mtDNA.log"
TRACE_SHA256 = {
    SHORT: "118fe4394ba6289d85d292709adb7295a0e48cac0524c15ba4bb01531095e2e1",
    LONG: "fd4cc485e5d6e410b18dc63f258242e67375010274e6ccd905739667b3f41279",
    UPDATED: "5f9539ad6f770d2b199d4fc7bb0c20e8940d5a4089e9f3f462f0ce6f5d320e87",
}
JARS = {
    "1.7.0": "8ed189fbdb8eb0d2fce9b47fcdb5ff86a75ef15c29af2b0fb62f0fec6d14bfa7",
    "1.7.1": "a9defb43ae57a5adbeb77152edb36a04f624c9bf8f12b755f461ea17f5dd45ae",
    "1.7.2": "c403ef2b49aee3f7ca614770aa11dd02f1d54ad120777d0135ae4dfc3b08cca2",
}


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(file, header, rows):
    with file.open("x") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def inputs(refs, output):
    # Preserve independent tutorial chains, identical sampling interval, label, and units.
    # No renamed, guessed, or differently defined model parameters enter the comparison.
    shared = ["Sample", "posterior", "likelihood", "prior", "treeLikelihood.1stpos",
              "treeLikelihood.2ndpos", "treeLikelihood.3rdpos", "treeLikelihood.noncoding"]
    reduced = []
    for source, label in [(SHORT, "historical"), (UPDATED, "updated")]:
        with (refs / source).open() as f:
            records = csv.DictReader((line for line in f if line.strip() and not line.startswith("#")),
                                     delimiter="\t")
            assert set(shared) <= set(records.fieldnames)
            path = output / (label + "-projection.log")
            write(path, shared, ([row[name] for name in shared] for row in records))
            reduced.append(path)
    design = output / "discrete.log"
    design2 = output / "discrete2.log"
    header = ["state", "category", "integer", "signed", "constant_real"]
    for path, shift in [(design, 0), (design2, 1)]:
        # Deliberately assign category names in the same order in both files.
        names = ["forest", "grass", "lake"]
        rows = ((i * 10, names[i % 3] if i < 3 else names[(i * 7 // 17 + shift) % 3],
                 i % 7, (i % 17 - 9.25) * 0.25, 2.5) for i in range(241))
        write(path, header, rows)
    conflict = output / "permuted-category.log"
    table = read(design2)
    for row in table:
        row["category"] = {"forest":"lake", "grass":"forest", "lake":"grass"}[row["category"]]
    write(conflict, header, ([row[k] for k in header] for row in table))
    boundary = output / "strict200.log"
    write(boundary, ["state", "alternating", "credible_boundary"],
          ((i, (i % 2) + 0.5, "common" if i < 190 else "rare") for i in range(200)))
    return {
        "short": ([refs / SHORT], "default", None),
        "long": ([refs / LONG], "default", None),
        "updated": ([refs / UPDATED], "default", None),
        "combined": (reduced, "default", None),
        "unaligned_burnin": ([refs / SHORT], "100099", None),
        "discrete": ([design], "0", None),
        "combined_discrete": ([design, design2], "0", None),
        "different_codebooks": ([design, conflict], "0", None),
        "strict200": ([boundary], "0", None),
        "unequal_steps": ([refs / SHORT, refs / LONG], "default", "step sizes"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    refs, out = args.refs.resolve(), args.out.resolve()
    out.mkdir()
    source = Path(__file__).with_name("original_estimates.java")
    jars = {r: refs / f"Tracer_v{r}_tracer.jar" for r in RELEASES}
    assert all(digest(jars[r]) == JARS[r] for r in jars)
    assert all(digest(refs / name) == sha for name, sha in TRACE_SHA256.items())
    subprocess.run(["javac", "-cp", str(jars["1.7.0"]), "-d", str(out), str(source)], check=True)
    cases = inputs(refs, out)
    spec = {k: dict(inputs=[str(p) for p in files], burnin=burn, expected_error=error)
            for k, (files, burn, error) in cases.items()}
    (out / "cases.json").write_text(json.dumps(spec, indent=2) + "\n")

    def run(task):
        release, case = task
        files, burnin, error = cases[case]
        dest = out / (release + "-" + case)
        proc = subprocess.run(["java", "-Xmx384m", "-Djava.awt.headless=true", "-cp",
                               str(out) + ":" + str(jars[release]), "original_estimates",
                               str(dest), burnin, *map(str, files)], text=True, capture_output=True)
        (dest / "stderr.txt").write_text(proc.stderr)
        assert (proc.returncode == 0 if error is None else error in proc.stderr), (task, proc.stderr)
        return release, case, proc.returncode

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        for result in pool.map(run, ((r, c) for r in RELEASES for c in cases)):
            print(*result, flush=True)


if __name__ == "__main__":
    main()
