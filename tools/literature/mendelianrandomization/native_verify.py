"""Check packaged first-order MR regression against slots returned by three original R releases."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def rows(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def value(text):
    return float("nan") if text in {"NA", "NaN"} else float(text)


def check(args):
    selected = {}
    controls = {}
    for version in ("0.7.0", "0.9.0", "0.10.0"):
        source = args.reference / version
        info = rows(source / "version.tsv")[0]
        assert info["version"] == version
        results = {}
        for path in sorted(source.glob("*.tsv")):
            parts = path.name.split(".")
            if len(parts) < 3 or parts[1] not in {"ivw", "egger"}:
                continue
            dataset, operation = parts[:2]
            input_file = source / (dataset + "-input.tsv")
            ld_file = source / (dataset + "-ld.tsv")
            key = path.stem
            hashes = (sha(input_file), sha(ld_file) if ld_file.exists() else None)
            out = args.output / key
            if key not in selected:
                command = ["java", "-Xmx256m", "-jar", str(args.jar), "mendelian-randomization", operation,
                           "--input", str(input_file), "--out", str(out)]
                if ld_file.exists():
                    command.extend(["--ld", str(ld_file)])
                if operation == "ivw":
                    command.extend(["--model", parts[2], "--distribution", parts[3]])
                if not out.exists():
                    run = subprocess.run(command, capture_output=True, text=True)
                    if run.returncode:
                        raise RuntimeError((key, run.stderr))
                selected[key] = hashes
            assert selected[key] == hashes, (key, "source dataset differs between package releases")
            gold = rows(path)
            observed = rows(out / (operation + ".tsv"))
            assert len(gold) == len(observed), (version, key, "result rows")
            compared = 0
            undefined = 0
            max_relative = 0.0
            delta = {}
            for reference, current in zip(gold, observed):
                for field, expected_text in reference.items():
                    if field in ("term", "distribution", "model"):
                        assert expected_text == current[field], (version, key, field)
                        continue
                    if field == "f_stat" and expected_text == "NA":
                        continue  # Slot is absent in older original editions.
                    expected = value(expected_text)
                    found = value(current[field])
                    if math.isnan(expected) or math.isnan(found):
                        assert math.isnan(expected) and math.isnan(found), (version, key, field, expected, found)
                        undefined += 1
                    else:
                        error = abs(found - expected) / (1 + abs(expected))
                        if not math.isfinite(error) or error > 2e-9:
                            raise ValueError((version, key, field, expected, found, error))
                        max_relative = max(max_relative, error)
                        delta[field] = max(delta.get(field, 0), error)
                    compared += 1
            results[key] = dict(rows=len(observed), checked_fields=compared, undefined=undefined,
                                max_scaled_difference=max_relative, reference_sha256=sha(path),
                                native_sha256=sha(out/(operation+".tsv")))
        assert len(results) == 61, (version, len(results))
        controls[version] = dict(R=info["R"], checks=results)
    report = dict(status="PASS", jar_sha256=sha(args.jar), versions=controls,
                  scenarios=len(selected), inputs={k:dict(association_sha256=h[0],ld_sha256=h[1]) for k,h in selected.items()},
                  methods="Independent and correlated first-order IVW plus normal, ordinary MR-Egger. Older package editions omit the F statistic slot; all other reference fields and undefined values are checked.",
                  datasets="28 measured lipid/CHD and six measured calcium/fasting glucose association summaries distributed with MendelianRandomization. Subsets and controlled recodings include ordered signed LD, jointly flipped alleles, zero effects and weak instruments.",
                  drivers={name:sha(Path(__file__).with_name(name)) for name in ("native_reference.R","native_verify.py")})
    with args.report.open("x",encoding="utf-8") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("reference","jar","output","report"):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    args.output.mkdir(exist_ok=True)
    check(args)
