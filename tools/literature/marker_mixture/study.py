# SPDX-License-Identifier: GPL-3.0-or-later
"""Check every P040 marker and cell assignment against mclust and retained aggregate controls."""
import hashlib
import json
from pathlib import Path

from verify import arguments, compare, execute, main, read, reference, require, sha, table

SPE = "e3bf8fc5d27a3c3c9bfebe4657ba14b5049bc9e84e2692fc5f001e73d7473bb6"
MARKERS = "00ba8ce3cb879bfc94da2ecb3dbbfe9adc06b9ecc79ca696f6f42f0ac957d777"
N = 870277
SEED = 220224
CONTROL = Path(__file__).resolve().parents[3]/"docs/literature/p040-spatial/P040-FIGS1-MARKER-SNR.tsv"


def inventory(ref):
    files = ["summary.tsv", "cells.tsv", "environment.txt"] + [f"{i}.bin" for i in range(1, 41)]
    return dict(spe_sha256=SPE, seed=SEED, reference_sha256=sha(Path(__file__).with_name("reference.R")),
                files={name: sha(ref/name) for name in files})


def control_hash():
    return hashlib.sha256(CONTROL.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def check():
    args = arguments(__doc__, True)
    jar = sha(args.jar)
    require(control_hash() == MARKERS, "Restore the original P040 marker control")
    if args.spe:
        require(sha(args.spe) == SPE, "Restore the P040 RDS from the pinned Zenodo release")
        ref = reference(args, "study", args.spe, SEED, args.work/"reference")
        require(sha(args.spe) == SPE, "Study input changed")
        (ref/"inputs.json").write_text(json.dumps(inventory(ref), indent=2)+"\n", encoding="utf8")
    else:
        ref = args.prepared
    pins = json.loads((ref/"inputs.json").read_bytes())
    require(pins == inventory(ref), "Prepared inputs changed")
    dest = execute(args, "native", ref/"cells.tsv", "--assignments", "false")
    finish(args, ref, dest, jar, pins)


def finish(args, ref, dest, jar, pins):
    """Validate a finished native run against the independently generated reference."""
    require(pins == inventory(ref), "Reference inventory changed")
    require(not (dest/"assignments.tsv").exists(), "Unexpected assignment export")
    comparison = compare(dest, ref, N, False)
    require(comparison["markers"] == 40 and comparison["assignments"] == N*40, "Incorrect panel")
    results = read(dest/"results.tsv")
    errors = {}
    rows = []
    for current, old in zip(results, read(CONTROL), strict=True):
        for name in ("marker", "model", "class1_n", "class2_n"):
            require(current[name] == old[name], f"Retained {name} differs for {old['marker']}")
        require(old["status"] == "completed" and int(old["cells"]) == N, "Historical control incomplete")
        for name in ("bic", "log_likelihood", "class1_mean", "class2_mean", "signal", "noise", "snr"):
            error = abs(float(current[name])-float(old[name]))
            require(error <= (1e-6 if name in ("bic", "log_likelihood") else 1e-10),
                    f"Retained {name} differs for {old['marker']} by {error}")
            errors[name] = max(error, errors.get(name, 0))
        rows.append([current["marker"], current["model"], current["class1_n"], current["class2_n"],
                     current["bic"], old["bic"], current["snr"], old["snr"], current["log2_snr"],
                     current["assignment_sha256"]])
    equal = [r["marker"] for r in results if r["model"] == "E"]
    require(equal == ["CD45", "CD3"], "Unexpected equal-variance markers")
    path = args.work/"P040-comparison.tsv"
    table(path, ["marker", "model", "class1_n", "class2_n", "bic", "retained_bic", "snr", "retained_snr",
                 "log2_snr", "assignment_sha256"], rows)
    require(sha(args.jar) == jar and control_hash() == MARKERS and pins == inventory(ref),
            "Inputs changed during validation")
    report = dict(jar_sha256=jar, study_sha256=sha(Path(__file__)),
                  verifier_sha256=sha(Path(__file__).with_name("verify.py")),
                  reference_sha256=pins["reference_sha256"], spe_sha256=SPE, control_sha256=MARKERS,
                  reference_inventory=pins, tables={path.name: sha(path)},
                  P040=dict(cells=N, equal=equal, variable=len(results)-len(equal), **comparison,
                            retained_max_absolute_error=errors))
    (args.work/"study.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
    print(f"Verified {N*40} classifications and 40 aggregate controls.")


if __name__ == "__main__":
    main(check)
