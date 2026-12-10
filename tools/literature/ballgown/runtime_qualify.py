"""Compare normal CLI outputs to independent unmodified Bioconductor R calls."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def check(value, message):
    if not value:
        raise ValueError(message)


def compare(expected, actual, categorical):
    a, b = read(expected), read(actual)
    check(len(a) == len(b) and a[0] == b[0], f"Dimension/header mismatch in {actual}")
    differences, finite, nonfinite = [], 0, 0
    for ra, rb in zip(a[1:], b[1:]):
        check(len(ra) == len(rb) == len(a[0]) and ra[:categorical] == rb[:categorical],
              f"Feature/row identity mismatch: {actual}")
        for x, y in zip(ra[categorical:], rb[categorical:]):
            if x in ("NA", "NaN", "Inf", "-Inf") or y in ("NA", "NaN", "Inf", "-Inf"):
                check(x == y, f"Nonfinite disagreement: {actual}")
                nonfinite += 1
            else:
                vx, vy = float(x), float(y)
                check(math.isclose(vx, vy, rel_tol=1e-11, abs_tol=1e-13), f"{actual}: {x} vs {y}")
                differences.append(abs(vx - vy))
                finite += 1
    return {"features": len(a) - 1, "columns": len(a[0]), "finite_values": finite,
            "matched_nonfinite": nonfinite, "max_abs_difference": max(differences, default=0),
            "byte_identical": sha(actual) == sha(expected), "source_output_sha256": sha(expected),
            "packaged_output_sha256": sha(actual)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--version", choices=["2.36.0","2.46.0"], required=True)
    p.add_argument("--r-library", type=Path, required=True)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--work", type=Path, required=True)
    args = p.parse_args()
    jar, out = args.jar.resolve(), args.work.resolve()
    check(sha(jar) == args.jar_sha256, "JAR digest mismatch")
    out.mkdir()
    direct = out / "direct"
    lib = args.r_library.resolve()
    env = dict(os.environ, R_LIBS_USER=str(lib), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    with (out / "direct.log").open("w") as log:
        subprocess.run([args.rscript, "--vanilla", str(Path(__file__).with_name("runtime_reference.R")),
                        args.version, str(direct)], env=env, stdout=log, stderr=subprocess.STDOUT, check=True)

    # Give every directory the same final name and use relative manifest paths. The untouched
    # direct R reference above uses the package's own distinct directory names.
    manifest = [["sample","directory"]]
    original_hashes = {}
    for index, (label, raw) in enumerate(read(direct / "samples.tsv")[1:]):
        relative = Path("technical-inputs") / str(index) / "quantification"
        destination = out / relative
        destination.mkdir(parents=True)
        for path in sorted(Path(raw).glob("*.ctab")):
            (destination / path.name).symlink_to(path)
            original_hashes[str(path)] = sha(path)
        manifest.append([label, str(relative)])
    write(out / "samples.tsv", manifest)
    ex = "expression-original"
    st = "stattest-original"
    measures = {"transcript":["FPKM","cov"], "gene":["FPKM"],
                "exon":["rcount","ucount","mrcount","cov","mcov","cov_sd","mcov_sd"],
                "intron":["rcount","ucount","mrcount"]}
    cases = [(f"{f}-{m}", ex, ["--feature",f,"--measure",m], 0, "")
             for f, ms in measures.items() for m in ms]
    group = ["--covariate","group","--reference","control"]
    cases.extend([
        ("category-fc", st, group+["--fold-change","true"], 0, ""),
        ("adjusted-gene", st, group+["--feature","gene","--adjust","sequencing batch","--fold-change","true"], 0, ""),
        ("two-group-difference", st, group+["--feature","intron","--measure","rcount","--log","false",
                                           "--lib-adjust","none","--fold-change","true"], 0, "estimated difference"),
        ("spline", st, ["--feature","exon","--measure","mcov","--covariate","time","--type","continuous",
                        "--df","3","--adjust","sequencing batch"], 0, ""),
        ("three-group", st, ["--feature","exon","--measure","ucount","--covariate","three",
                              "--fold-change","true"], 0, "only available for 2-group"),
        ("no-library-adjustment", st, group+["--feature","transcript","--measure","cov","--lib-adjust","none"], 0, ""),
        ("filtered-transcript", st, group+["--feature","transcript","--fold-change","true","--min-transcript-fpkm-variance","1"], 0, ""),
        ("filtered-gene", st, group+["--feature","gene","--fold-change","true","--min-transcript-fpkm-variance","1"], 0, ""),
        ("empty-filter", st, group+["--min-transcript-fpkm-variance","1e200"], 2, "No transcript exceeds"),
        ("singleton", st, ["--covariate","singleton"], 2, "two replicates"),
        ("absent-phenotype", st, ["--covariate","absent"], 2, "phenotype"),
        ("mismatched-release", ex, ["--version","2.46.0" if args.version == "2.36.0" else "2.36.0"], 3, "Install Ballgown"),
        ("missing-library", ex, ["--r-library",str(out/"missing-library-path")], 3, "r-library"),
        ("impossible-gene-cov", ex, ["--feature","gene","--measure","cov"], 2, "measurement")])
    different = out / "different-geometry"
    shutil.copytree(Path(manifest[1][1]) if Path(manifest[1][1]).is_absolute() else out/manifest[1][1], different)
    exon = different / "e_data.ctab"
    rows = read(exon)
    rows[1][rows[0].index("end")] = str(int(rows[1][rows[0].index("end")]) + 1)
    write(exon, rows)
    write(out/"geometry.tsv", [manifest[0], manifest[1], ["different",str(different)]])
    cases.append(("geometry", ex, ["--samples",str(out/"geometry.tsv")], 2, "common assembly"))

    def execute(case):
        name, op, extra, expected_status, note = case
        target = out / name
        flags = {"--samples":str(out/"samples.tsv"), "--r-library":str(lib), "--rscript":args.rscript,
                 "--version":args.version, "--out":str(target)}
        if op == st:
            flags["--phenotypes"] = str(direct/"phenotypes.tsv")
        flags.update(dict(zip(extra[::2], extra[1::2])))
        cmd = ["java","-jar",str(jar),"ballgown",op]
        for k, value in flags.items():
            cmd.extend([k, value])
        with (out/(name+".log")).open("w") as log:
            status = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        check(status == expected_status, f"{name}: expected {expected_status}, got {status}; see {target}/WARNINGS.md")
        if expected_status or note:
            warnings = (target/"WARNINGS.md").read_text()
            check(note.lower() in warnings.lower(), f"{name}: missing warning '{note}'")
        record = {"exit":status, "required_diagnostic":note}
        if status:
            check(not (target/"expression.tsv").exists() and not (target/"stattest.tsv").exists(), f"{name}: partial result")
            return name, record
        result = target / ("expression.tsv" if op == ex else "stattest.tsv")
        record.update(compare(direct/(name+".tsv"), result, 1 if op == ex else 2))
        settings = dict(read(target/"settings.tsv")[1:])
        check(settings["ballgown"] == args.version, "Unverified executed version")
        if name.startswith("filtered-"):
            before, after = read(direct/"filter-counts.tsv")[1]
            check(settings["transcripts_before_filter"] == before and settings["transcripts_after_filter"] == after,
                  "Unexpected transcript-filter count")
            record.update(transcripts_before_filter=int(before), transcripts_after_filter=int(after))
        check(len(read(target/"input-files.tsv")) == 101, "Missing input hashes")
        return name, record

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1,args.workers)) as pool:
        results = dict(pool.map(execute, cases))
    check(all(sha(Path(k)) == v for k,v in original_hashes.items()), "Original example inputs changed")
    report = {"status":"PASS","jar_sha256":args.jar_sha256,"version":args.version,
              "r_packages":dict(read(direct/"versions.tsv")[1:]),"samples":20,"original_ctab_files":len(original_hashes),
              "dataset":"Upstream simulated Ballgown example on human reference coordinates.",
              "source_ctab_bytes_preserved":True,"samples_reversed":True,"phenotypes_matched_by_id":True,
              "same_directory_basename":True,"qualified_cases":len(results),"cases":results}
    (out/"qualification.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
