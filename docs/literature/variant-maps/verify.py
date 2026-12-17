"""Check variant-maps against installed maps/sf on synthetic aggregate frequencies only."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import struct
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "work", "receipt", "rscript"):
        parser.add_argument("--" + key, type=Path, required=True)
    options = parser.parse_args()
    work = options.work.resolve()
    receipt = options.receipt.resolve()
    check(not receipt.exists(), "Choose a new receipt path")
    jar = options.jar.resolve(strict=True)
    runtime = options.rscript.resolve(strict=True)
    java = options.java.resolve(strict=True)
    reference = Path(__file__).resolve().with_name("reference.R")
    jar_sha = sha(jar)
    work.mkdir()
    groups = work / "groups.tsv"
    areas = work / "areas.tsv"
    groups.write_text("region\tvariant\tpeople\taf\nNorth\trsDemo\t1000\t0.0125\n"
                      "Island\trsDemo\t200\t0.005\nEast\trsDemo\t600\t0\n"
                      "Pacific\trsDemo\t250\t0.002\nSmall\trsDemo\t199\t0.02\n",
                      encoding="utf-8")
    assignment = ("country\tregion\nSweden\tNorth\nNorway\tNorth\nDenmark\tNorth\n"
                  "UK\tIsland\nChina\tEast\nFiji\tPacific\nUSA\tSmall\n")
    areas.write_text(assignment, encoding="utf-8")

    def invoke(label, args, code=0, required=None, rscript=runtime):
        out = work / label
        proc = subprocess.run([java, "-jar", jar, "variant-maps", *args, "--rscript", rscript,
                               "--out", out, "--no-config", "--no-log"], cwd=work, timeout=360,
                              capture_output=True, text=True, errors="replace")
        check(proc.returncode == code, f"{label} exit {proc.returncode}\n{proc.stdout}\n{proc.stderr}")
        status = json.loads((out / "analysis-status.json").read_text(encoding="utf-8"))
        check(status["exit_code"] == code, status)
        if required:
            warning = (out / "WARNINGS.md").read_text(encoding="utf-8")
            check(required in warning and required in proc.stderr, warning)
        if code:
            marker = {2: "FAIL2", 3: "SKIP3"}[code]
            check(marker in warning and marker in proc.stderr, warning)
            check(not any(p.suffix in (".geojson", ".png", ".tsv", ".R") for p in out.rglob("*")),
                  f"{label} published partial results")
        return out

    countries = invoke("keys", ["countries"])
    keys = [row["country"] for row in table(countries / "countries.tsv")]
    check(len(keys) == len(set(keys)) and {"UK", "USA", "Sweden", "Fiji"} <= set(keys), keys)
    args = ["plot", "--groups", groups, "--areas", areas]
    out = invoke("valid", args, required="Omitted 1 region below")
    check((countries / "countries.tsv").read_bytes() == (out / "countries.tsv").read_bytes(),
          "Plot and country list differ")
    versions, = table(out / "versions.tsv")
    doc = json.loads((out / "regions.geojson").read_text(encoding="utf-8"))
    features = doc["features"]
    expected = {"North": (1000, .0125), "Island": (200, .005), "East": (600, 0.), "Pacific": (250, .002)}
    check(len(features) == len(expected), "Wrong number of map features")
    observed = {}
    for feature in features:
        p = feature["properties"]
        check(p["variant"] == "rsDemo", p)
        check(feature["geometry"]["type"] in ("Polygon", "MultiPolygon"), p)
        observed[p["region"]] = p["people"], p["af"]
    check(observed == expected, observed)
    members = table(out / "membership.tsv")
    check([(r["country"], r["region"]) for r in members] ==
          [("Sweden", "North"), ("Norway", "North"), ("Denmark", "North"),
           ("UK", "Island"), ("China", "East"), ("Fiji", "Pacific")], members)
    for r in members:
        check((int(r["people"]), float(r["af"])) == expected[r["region"]], r)
    for png, dimensions in [("world.png", (2400, 1500)), ("europe.png", (1800, 1300))]:
        image = (out / png).read_bytes()
        check(image[:8] == b"\x89PNG\r\n\x1a\n" and struct.unpack(">II", image[16:24]) == dimensions, png)
    subprocess.run([runtime, "--vanilla", reference, out / "regions.geojson"],
                   cwd=work, check=True, timeout=300)
    invoke("missing", args, 3, "Cannot start", work / "missing-Rscript")
    invalid = work / "invalid.tsv"
    invalid.write_text(assignment.replace("Sweden", "AbsentCountry"), encoding="utf-8")
    invoke("unknown", args[:-1] + [invalid], 2, "Unknown maps country")
    duplicate = work / "duplicate.tsv"
    duplicate.write_text(assignment + "UK\tNorth\n", encoding="utf-8")
    invoke("duplicate", args[:-1] + [duplicate], 2, "Duplicate UK")
    check(sha(jar) == jar_sha, "Jar changed during verification")
    result = {"command": "variant-maps", "paper": "R001", "fixture": "synthetic aggregate frequencies",
              "jar_sha256": jar_sha, "verifier_sha256": sha(Path(__file__)),
              "reference_sha256": sha(reference), "versions": versions, "countries": len(keys),
              "groups": len(expected), "omitted_groups": 1, "maps": ["world", "europe"],
              "relative_symmetric_difference_below": 1e-8,
              "exit_checks": {"missing_runtime": 3, "unknown_country": 2, "duplicate_country": 2}}
    with receipt.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, sort_keys=True, indent=2)
        stream.write("\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
