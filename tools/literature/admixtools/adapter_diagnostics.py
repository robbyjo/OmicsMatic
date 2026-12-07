"""Qualify the original C command line against the packaged adapter on public ADMIXTOOLS examples."""
import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def subset(data, destination, interval=97):
    """Systematic SNP sampling in original order. Preserve every original individual and allele code."""
    destination.mkdir()
    ind = (data / "allmap.ind").read_bytes()
    nind = len(ind.splitlines())
    stride = max(48, (nind + 3) // 4)
    code = b"0129"
    sites = 0
    chromosomes = set()
    with (data / "allmap.geno").open("rb") as geno, (data / "allmap.snp").open("rb") as snps, \
            (destination / "subset.geno").open("wb") as out, (destination / "subset.snp").open("wb") as markers:
        signature, ni, ns, *_ = geno.read(stride).rstrip(b"\0").split()
        assert signature == b"GENO" and int(ni) == nind
        for i, marker in enumerate(snps):
            packed = geno.read(stride)
            assert len(packed) == stride
            if i % interval != 0:
                continue
            markers.write(marker)
            chromosomes.add(marker.split()[1].decode())
            out.write(bytes(code[(packed[j // 4] >> (6 - 2 * (j % 4))) & 3] for j in range(nind)) + b"\n")
            sites += 1
        assert i + 1 == int(ns) and not geno.read(1)
    (destination / "subset.ind").write_bytes(ind)
    return {"reference": "allmap", "source_markers": int(ns), "individuals": nind, "retained_markers": sites,
            "represented_chromosomes": sorted(chromosomes), "first_index_zero": 0, "stride": interval,
            "genotype_format": "original PACKEDANCESTRYMAP to EIGENSTRAT text"}


def run(command, directory):
    proc = subprocess.run(list(map(str, command)), cwd=directory, capture_output=True, check=False)
    return proc.returncode, proc.stdout.decode("latin1"), proc.stderr.decode("latin1")


def argv(options):
    return [item for key, value in options.items() for item in ("--" + key, str(value))]


def sparse_controls(java, runtime, work, releases):
    """Verify original low-block placeholders vs a balanced true null with identical displayed D and Z."""
    p = work / "balanced-control"
    p.mkdir()
    (p / "test.geno").write_text("".join("20" + ("20" if j % 2 else "02") + ("2" if j < 3 else "9")
                                         + "\n" for j in range(1, 21)))
    (p / "test.snp").write_text("".join(f"rs_site_{j} {j} 0.10 10000000 A G\n" for j in range(1, 21)))
    (p / "test.ind").write_text("".join(f"ind_{x} F {x}\n" for x in "ABCDE"))
    quartets = p / "mixed"
    quartets.write_text("A B C D\nA B C E\n")
    (p / "sparse").write_text("A B C E\n")
    params = "genotypename: test.geno\nsnpname: test.snp\nindivname: test.ind\npopfilename: mixed\n"
    outcomes = []
    for version in releases:
        exe = runtime / version / "bin/qpDstat"
        (p / "par").write_text(params + "printssize: YES\n")
        rc, stdout, _ = run([exe, "-p", "par"], p)
        counted = [line.split()[1:] for line in stdout.splitlines() if line.strip().startswith("result:")]
        assert rc == 0 and [int(row[-1]) for row in counted] == [20, 0]
        (p / "par").write_text(params + "printssize: NO\n")
        rc, stdout, _ = run([exe, "-p", "par"], p)
        hidden = [line.split()[1:] for line in stdout.splitlines() if line.strip().startswith("result:")]
        assert rc == 0 and hidden == [row[:-3] for row in counted] and all(float(row[-2]) == float(row[-1]) == 0 for row in hidden)
        for group, expected in (("mixed", 0), ("sparse", 2)):
            out = p / (version + "-" + group)
            options = {k: p / ("test." + k) for k in ("geno", "snp", "ind")}
            options.update({"populations": p / group, "runtime-dir": exe.parent, "release": version,
                            "printssize": "false", "out": out})
            code, _, err = run([*java, "qpdstat-original", *argv(options)], work)
            assert code == expected and "A B C E" in err, (version, group, code, err)
            if group == "mixed":
                with (out / "results.tsv").open() as f:
                    head, *rows = csv.reader(f, delimiter="\t")
                assert rows == hidden and len(head) == 6
            else:
                assert not (out / "results.tsv").exists() and not (out / "report.txt").exists()
            checked = [line.strip().split()[1:] for line in (out / "count-audit.log").read_text().splitlines()
                       if line.strip().startswith("result:")]
            assert checked == (counted if group == "mixed" else counted[1:])
            outcomes.append({"release": version, "source_count_enabled_rows": counted,
                             "requested_source_count_suppressed_rows": hidden, "cohort": "constructed balanced genotypes",
                             "design": group, "expected_exit": expected, "packaged_exit": code,
                             "unsupported_quartet_named": True, "verified_against_original_count_enabled_output": True})
    return outcomes


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "source", "runtime", "work", "json"):
        arg.add_argument("--" + name, type=Path, required=True)
    arg.add_argument("--sha256", required=True)
    args = arg.parse_args()
    args.jar = args.jar.resolve()
    assert sha(args.jar) == args.sha256
    source = args.source.resolve()
    runtime = args.runtime.resolve()
    work = args.work.resolve()
    work.mkdir(parents=True)
    inputs = work / "biological input"
    receipt = {"status": "PASS", "producer_sha256": args.sha256, "genuine_controls": [], "diagnostics": [],
               "original_releases": ["2017-06-12", "5.1", "7.0.1"]}
    receipt["example_subset"] = subset(source / "work/data", inputs)
    examples = source / "sources/7.0.1/examples"
    links = work / "relative aliases"
    links.mkdir()
    for key in ("geno", "snp", "ind"):
        (links / ("aliased input." + key)).symlink_to(Path("..") / inputs.name / ("subset." + key))
    for group in ("list_qpDstat1", "list_qp3Pop"):
        shutil.copyfile(examples / group, inputs / group)
    paths = {k: links / ("aliased input." + k) for k in ("geno", "snp", "ind")}
    before = {p.name: sha(p) for p in inputs.iterdir()}
    java = [shutil.which("java"), "-jar", args.jar, "admixtools"]
    releases = receipt["original_releases"]
    for label, release, program, population, settings, direct_settings in (
        ("dstat-published-2017", releases[0], "qpDstat", "list_qpDstat1", {}, {}),
        ("f4-with-standard-error", releases[1], "qpDstat", "list_qpDstat1",
         {"f4mode": "true", "printsd": "true", "printssize": "false"}, {"f4mode": "YES", "printsd": "YES", "printssize": "NO"}),
        ("outgroup-f3", releases[2], "qp3Pop", "list_qp3Pop",
         {"outgroupmode": "true", "seed": 611}, {"outgroupmode": "YES", "seed": 611}),
    ):
        direct = work / (label + "-source")
        direct.mkdir()
        for key, path in paths.items():
            os.link(path.resolve(), direct / ("input." + key))
        shutil.copyfile(inputs / population, direct / "populations")
        params = {"genotypename": "input.geno", "snpname": "input.snp", "indivname": "input.ind",
                  "popfilename": "populations", **direct_settings}
        (direct / "par").write_text("".join(f"{k}: {v}\n" for k, v in params.items()))
        exe = runtime / release / "bin" / program
        direct_code, direct_log, direct_err = run([exe, "-p", "par"], direct)
        (direct / "stdout.txt").write_text(direct_log)
        (direct / "stderr.txt").write_text(direct_err)
        assert direct_code == 0, (label, direct_err[-800:])
        result = work / (label + "-package")
        opts = {**paths, "release": release, "out": result, "populations": inputs / population,
                "runtime-dir": exe.parent.parent, "binary-sha256": sha(exe), **settings}
        code, _, err = run([*java, program.lower() + "-original", *argv(opts)], work)
        assert code == 0, (label, err, direct_log[-1500:])
        scientific = [s.strip().split()[1:] for s in direct_log.splitlines() if s.strip().startswith("result:")]
        packaged = [s.strip().split()[1:] for s in (result / "report.txt").read_text().splitlines()
                    if s.strip().startswith("result:")]
        with (result / "results.tsv").open() as f:
            head, *rows = csv.reader(f, delimiter="\t")
        assert scientific and rows == scientific == packaged, (label, rows, scientific)
        receipt["genuine_controls"].append({"name": label, "original_program": program, "release": release,
                "program_sha256": sha(exe), "source_exit": direct_code, "packaged_exit": code, "parameters": direct_settings,
                "rows": len(rows), "all_reported_fields": sum(map(len, rows)), "columns": head,
                "all_values_and_population_order_equal": True, "result_tsv_sha256": sha(result / "results.tsv")})
    malformed = work / "bad-groups"
    malformed.write_text("Han French Yoruba\n")
    absent = work / "not-present"
    no_calls = work / "unknown-populations"
    no_calls.write_text("UNKNOWN_A UNKNOWN_B UNKNOWN_C UNKNOWN_D\n")
    base = {**paths, "release": "7.0.1", "populations": inputs / "list_qpDstat1"}
    negs = [
        ("missing-executable", "qpdstat", {"executable": absent}, 3, "missing"),
        ("wrong-program-banner", "qpdstat", {"executable": runtime / "7.0.1/bin/qp3Pop"}, 3, "version: 970"),
        ("wrong-release-banner", "qpdstat", {"executable": runtime / "5.1/bin/qpDstat"}, 3, "version: 970"),
        ("binary-pin-mismatch", "qpdstat", {"binary-sha256": "0" * 64}, 3, "differs"),
        ("unavailable-genotypes", "qpdstat", {"geno": absent}, 3, "missing geno"),
        ("bad-population-arity", "qpdstat", {"populations": malformed}, 2, "4 ordered"),
        ("empty-population", "qpdstat", {"populations": no_calls}, 2, ""),
        ("unsupported-source-parameter", "qp3pop", {"release": "2017-06-12", "outgroupmode": "true"}, 2, "did not support"),
        ("zero-block-length", "qpdstat", {"blgsize": "0"}, 2, "blgsize"),
        ("wrong-release-name", "qpdstat", {"release": "X"}, 2, "release"),
        ("malformed-binary-pin", "qpdstat", {"binary-sha256": "123"}, 2, "full sha-256"),
    ]
    for label, command, overrides, expected, diagnostic in negs:
        result = work / label
        options = {**base, **overrides, "out": result}
        if "executable" not in options:
            options["runtime-dir"] = runtime / options["release"] / "bin"
        code, _, err = run([*java, command + "-original", *argv(options)], work)
        error = (result / "WARNINGS.md").read_text() if (result / "WARNINGS.md").is_file() else err
        assert code == expected and diagnostic in error.lower(), (label, code, error)
        assert not any((result / name).exists() for name in ("results.tsv", "report.txt", "coefficients.tsv", "graph.txt", "graph.dot"))
        receipt["diagnostics"].append({"name": label, "expected_exit": expected, "observed_exit": code,
                                      "no_scientific_products": True, "warning_published": (result / "WARNINGS.md").is_file()})
    protected = work / "existing"
    protected.mkdir()
    (protected / "marker").write_text("retain")
    rc, _, _ = run([*java, "qpdstat-original", *argv({**base, "out": protected})], work)
    assert rc == 2 and list(protected.iterdir()) == [protected / "marker"] and (protected / "marker").read_text() == "retain"
    receipt["diagnostics"].append({"name": "existing-output-preserved", "expected_exit": 2, "observed_exit": rc,
                                   "existing_data_unchanged": True})
    assert before == {p.name: sha(p) for p in inputs.iterdir()}
    receipt["all_inputs_unchanged"] = True
    receipt["sparse_snp_controls"] = sparse_controls(java, runtime, work, releases)
    args.json.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
