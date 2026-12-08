"""Exercise the packaged caller with actual observed fragments and independently missing prerequisites."""
import csv
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import sys
from original_compare import compare
from original_profiles import RUNTIME
from original_references import digest, save


def main(stage, jar):
    root = stage / "diagnostics"
    root.mkdir(exist_ok=True)
    source = stage / "direct/mcf7/Chimeric.out.junction"
    ref = next((stage / "ctat-extracted").glob("*/ctat_genome_lib_build_dir"))
    first_read = RUNTIME / "testing/data/MCF7f_1.fq.gz"
    second_read = RUNTIME / "testing/data/MCF7f_2.fq.gz"
    compressed = root / "observations.junction.gz"
    with source.open("rb") as reader, gzip.open(compressed, "wb") as writer:
        shutil.copyfileobj(reader, writer)
    incomplete = root / "missing-footer.junction"
    incomplete.write_bytes(b"\n".join(source.read_bytes().splitlines()[:-1]) + b"\n")
    zero = root / "zero.junction"
    zero.write_text("# Nreads 0\tNchimeric 0\n")
    cases = [
        ("missing-executable", 3, ["--star-fusion", str(root / "absent-caller"), "--junctions", str(source)], "Restore"),
        ("missing-reference", 3, ["--genome-lib", str(root / "absent-reference"), "--junctions", str(source)], "CTAT"),
        ("right-without-left", 2, ["--junctions", str(source), "--right", str(second_read)], "--right requires --left"),
        ("missing-fragment-footer", 2, ["--junctions", str(incomplete)], "# Nreads"),
        ("zero-fragment-footer", 2, ["--junctions", str(zero)], "zero"),
        ("missing-trinity", 3, ["--junctions", str(source), "--left", str(first_read), "--right", str(second_read), "--inspector", "validate", "--denovo-reconstruct", "true"], "dependency"),
        ("compressed-junctions", 0, ["--junctions", str(compressed)], None),
    ]
    results = []
    for name, expected, opts, word in cases:
        out = root / name
        args = ["java", "-jar", str(jar), "star-fusion", "original", "--out", str(out)]
        if "--genome-lib" not in opts:
            args.extend(["--genome-lib", str(ref)])
        if "--star-fusion" not in opts:
            args.extend(["--star-fusion", str(RUNTIME / "bin/star-fusion")])
        completed = subprocess.run(args + opts, capture_output=True, text=True, timeout=1200)
        notice = (out / "WARNINGS.md").read_text() if (out / "WARNINGS.md").exists() else ""
        response = completed.stdout + completed.stderr + notice
        assert completed.returncode == expected, (name, completed.returncode, response[-500:])
        assert not word or word.lower() in response.lower(), (name, response[-500:])
        assert expected == 0 or not (out / "summary.tsv").exists()
        item = dict(profile=name, expected=expected, observed=completed.returncode)
        if name == "missing-trinity":
            log = (out / "caller.log").read_text()
            assert "TRINITY_HOME" in log
            item["source_message"] = "Original FusionInspector requires TRINITY_HOME for optional reconstruction."
        if name == "compressed-junctions":
            item["extended"] = compare(stage / "direct/junctions/star-fusion.fusion_predictions.tsv", out / "original/star-fusion.fusion_predictions.tsv")
        results.append(item)
    historical = stage / "inspect-modern-reporter-fail"
    if historical.is_dir():
        assert json.loads((historical / "analysis-status.json").read_text())["exit_code"] == 2
        assert "no SQ lines present" in (historical / "caller.log").read_text()
        assert not (historical / "summary.tsv").exists()
        results.append(dict(profile="igv-reports-1.17.0-incompatible-html", observed=2,
                            replacement="igv-reports 1.0.2", failed_scientific_summary_published=False))
    save(stage / "ORIGINAL-DIAGNOSTICS.json", dict(status="PASS", jar_sha256=digest(jar), profiles=results))


if __name__ == "__main__":
    main(*[Path(arg).resolve() for arg in sys.argv[1:]])
