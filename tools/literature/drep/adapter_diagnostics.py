#!/usr/bin/env python3
"""Exercise original dRep CLI status and validation using previously published environmental assemblies."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        checksum = hashlib.sha256()
        for block in iter(lambda: stream.read(1 << 20), b""):
            checksum.update(block)
    return checksum.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "runtime", "genomes", "work", "receipt"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--sha256", required=True)
    a = parser.parse_args()
    assert sha(a.jar) == a.sha256, "incorrect producer"
    a.work.mkdir(parents=True, exist_ok=False)
    roots = [Path(line) for line in a.genomes.read_text().splitlines() if line.strip()]
    roots = [(a.genomes.parent / path).absolute() for path in roots]
    assert len(roots) >= 2
    inputs = a.work / "inputs with spaces"
    inputs.mkdir()
    roster = inputs / "genomes.list"
    selected = roots[:2]
    for path in selected:
        (inputs / path.name).symlink_to(os.path.relpath(path, inputs))
    roster.write_text("".join(path.name + "\n" for path in selected))
    broken = inputs / "missing.list"
    broken.write_text("missing.fna\n")
    duplicate = inputs / "duplicate.list"
    duplicate.write_text((selected[0].name + "\n") * 2)
    quality = inputs / "malformed.csv"
    quality.write_text("genome,bogus\n" + selected[0].name + ",1\n")
    badbin = a.work / "wrong-runtime" / "bin"
    badbin.mkdir(parents=True)
    (badbin / "python").symlink_to((a.runtime / "bin/python").resolve())
    (badbin / "dRep").write_text("#!/usr/bin/env python\n# Wrong entrypoint, must never be run.\n")
    # Exercise the released squareform error path, which calls sys.exit() with status 0.
    # Only the disposable Mash shim changes one diagonal result from the authentic run.
    fault = a.work / "asymmetric-mash" / "bin"
    fault.mkdir(parents=True)
    for name in ("python", "dRep", "fastANI"):
        (fault / name).symlink_to((a.runtime / "bin" / name).absolute())
    mash = fault / "mash"
    mash.write_text("#!/usr/bin/python3\nimport os,subprocess,sys\nreal=" + repr(str((a.runtime / "bin/mash").absolute())) +
                    "\nif len(sys.argv)<2 or sys.argv[1]!='dist': os.execv(real,[real,*sys.argv[1:]])\n" +
                    "data=subprocess.check_output([real,*sys.argv[1:]],text=True).splitlines()\n" +
                    "for row in data:\n f=row.split('\\t')\n if f[0]==f[1]: f[2]='0.2'\n print('\\t'.join(f))\n")
    mash.chmod(0o700)
    before = {p.name: sha(p) for p in selected}
    outcomes = []

    def run(name, op, status, options=(), genome_list=roster, runtime=a.runtime, expect=None):
        destination = a.work / name
        argv = ["java", "-jar", str(a.jar), "drep", op, "--out", str(destination), "--genomes", str(genome_list),
                "--runtime-dir", str(runtime), *options]
        with (a.work / (name + ".log")).open("wb") as log:
            result = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, timeout=240)
        assert result.returncode == status, (name, result.returncode, (a.work / (name + ".log")).read_text()[-1800:])
        state = json.loads((destination / "analysis-status.json").read_text())
        assert state["exit_code"] == status
        warning = destination / "WARNINGS.md"
        if expect:
            assert expect.lower() in warning.read_text().lower(), (name, warning.read_text())
        products = sorted(p.name for p in destination.iterdir())
        if status:
            assert not set(products).intersection({"data_tables", "figures", "warnings.txt", "dereplicated_genomes"})
        outcome = {"name":name, "operation":op, "expected_exit":status, "actual_exit":result.returncode,
                   "status":state["status"], "products":products, "warning_checked":expect}
        outcomes.append(outcome)
        return destination, outcome

    run("missing-runtime", "compare-original", 3, runtime=a.work / "absent", expect="bin/python")
    run("wrong-entry-script", "compare-original", 3, runtime=badbin.parent, expect="unmodified PyPI")
    run("missing-assembly", "compare-original", 3, genome_list=broken, expect="Genome FASTA")
    run("duplicate-assembly-id", "compare-original", 2, genome_list=duplicate, expect="Duplicate genome basename")
    run("conflicting-quality-settings", "dereplicate-original", 2,
        ["--ignore-genome-quality","true","--completeness","90"], expect="conflicts")
    run("unsupported-fastani-coverage", "compare-original", 2, ["--algorithm","fastANI","--coverage-method","total"],
        expect="only larger")
    run("original-malformed-quality-table", "dereplicate-original", 2, ["--genome-info",str(quality)],
        expect="did not finish")
    failed, fault_result = run("source-zero-exit-incomplete", "compare-original", 2,
        ["--algorithm","fastANI","--processors","2"], runtime=fault.parent, expect="exit 0")
    assert "database passed in is not symmetrical" in (failed / "runtime.log").read_text()
    fault_result["original_process_exit"] = 0
    fault_result["technical_control"] = "Disposable Mash shim changes the original self-distance to 0.2. The unmodified dRep squareform error handler exits zero before writing scientific results."
    destination, result = run("real-relative-fasta-space-path", "compare-original", 0,
                              ["--algorithm","fastANI","--primary-ani","0.90","--secondary-ani","0.95","--processors","2"])
    tables = destination / "data_tables"
    with (tables / "Cdb.csv").open() as stream:
        clusters = list(csv.DictReader(stream))
    assert {r["genome"] for r in clusters} == set(before)
    assert all(r["comparison_algorithm"] == "fastANI" for r in clusters)
    result["retained_genomes"] = len(clusters)
    result["secondary_clusters"] = len({r["secondary_cluster"] for r in clusters})
    result["source_tables_readback"] = {p.name: sha(p) for p in sorted(tables.glob("*.csv"))}
    if not (a.runtime / "bin/checkm").exists() and not any((Path(d)/"checkm").is_file() for d in os.get_exec_path()):
        run("checkm-not-installed", "dereplicate-original", 3, expect="Install checkm")
    assert before == {p.name: sha(p) for p in selected}
    receipt = {"status":"PASS","producer_sha256":a.sha256,"release":"2.6.2","source_sdist_sha256":
               "8f5f65f4d20a84bdd79a869a181575a867c18847d4348e86d7845677d7faf6b1","cases":outcomes,
               "input_genomes_sha256":before,"input_bytes_unchanged":True}
    a.receipt.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"status":"PASS","cases":len(outcomes)}))


if __name__ == "__main__":
    main()
