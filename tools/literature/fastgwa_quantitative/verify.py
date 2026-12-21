#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare prepared quantitative fastGWA captures with direct 1.94.1 runs on simulated families."""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

WINDOWS = "2529bccb2f685332f115726c3cb2bf8cab91f12ae3344a991e3a52d751bdb07e"
LIBOMP = "ee9ce7570217bbccf87d569eb06e71fe9ec246899d2b2fe4fd918215e29e1c79"


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def prepare(folder):
    import numpy as np
    n, m = 512, 4096
    rng = np.random.Generator(np.random.PCG64(20261122))
    p = .10 + .35 * rng.random(m)
    parents = [rng.binomial(1, p[:, None, None], size=(m, n // 4, 2)) for _ in range(2)]
    g = np.empty((m, n), dtype=np.int8)
    for child in range(4):
        g[:, child::4] = sum(np.take_along_axis(a, rng.integers(0, 2, size=(m, n // 4, 1)), 2)[:, :, 0]
                             for a in parents)
    sex = np.arange(n) % 2
    age = rng.uniform(25, 70, n)
    family = np.repeat(rng.normal(0, 1.5, n // 4), 4)
    trait = 8 + family + .02 * (age - 45) + .2 * sex + .17 * g[0] + rng.normal(0, 1.35, n)
    noise = rng.normal(size=n)
    ids = [f"G{i // 4 + 1:04d}\tB{i + 1:05d}" for i in range(n)]
    coded = np.array([3, 2, 0], dtype=np.uint8)[g].reshape(-1, 4)
    bed = coded[:, 0] + (coded[:, 1] << 2) + (coded[:, 2] << 4) + (coded[:, 3] << 6)
    (folder / "input.bed").write_bytes(bytes([108, 27, 1]) + bed.tobytes())
    (folder / "input.bim").write_bytes("".join(
        f"{j // 1024 + 1}\tfv{j+1:05d}\t0\t{(j%1024+1)*10000}\tA\tG\n" for j in range(m)).encode())
    (folder / "input.fam").write_bytes("".join(
        f"{k}\t0\t0\t{1+s}\t-9\n" for k, s in zip(ids, sex)).encode())
    for name, values in (("trait", trait), ("age", age), ("sex", 1 + sex), ("noise", noise),
                         ("middle", trait + 1.45 * noise)):
        (folder / name).write_bytes("".join(
            f"{k}\t{float(v):.17g}\n" for k, v in zip(ids, values)).encode())


def make_request(exe, model, pheno, out, maf=0.01):
    req = dict(schema_version=1, mode="RUN", profile="GCTA-1.94.1", engine="original",
               model=model, out=out, runtime=str(exe), preparation_note="Synthetic families with complete trait and two fixed covariates.",
               genotypes={k: "input." + k for k in ("bed", "bim", "fam")},
               phenotype=pheno, qcovar="age", covar="sex", maf=maf)
    if model == "FASTGWA_MLM":
        req.update(sparse=dict(ids="sparse.grm.id", values="sparse.grm.sp"), seed=2026)
    return req

def run(cwd, command, expected=0):
    result = subprocess.run(command, cwd=cwd, capture_output=True, timeout=180)
    if result.returncode != expected:
        detail = (result.stderr or result.stdout)[:950].decode(errors="replace")
        raise ValueError(f"{command[0]} returned {result.returncode} instead of {expected}. {detail}")


def verify(args):
    import numpy as np
    exe = args.runtime.resolve()
    jar = args.jar.resolve()
    base = args.out.resolve()
    require(os.name == "nt" and sha(exe) == WINDOWS and sha(exe.with_name("libomp.dll")) == LIBOMP,
            "This qualification requires the pinned Windows EXE and matching adjacent libomp.dll")
    base.mkdir(parents=True, exist_ok=False)
    prepare(base)
    original = (base / "input.bed").read_bytes()
    changed = bytearray(original)
    changed[3] = 0x55  # four missing calls at the first SNP
    changed[131:163] = b"\x55" * 32  # the next SNP fails the 10% missingness threshold
    (base / "miss.bed").write_bytes(changed)
    for ext in ("bim", "fam"):
        (base / ("miss." + ext)).write_bytes((base / ("input." + ext)).read_bytes())

    def direct(label, opts):
        run(base, [exe, *opts, "--thread-num", "1", "--out", label])

    direct("grm", ["--bfile", "input", "--make-grm", "--make-grm-alg", "0"])
    direct("sparse", ["--grm", "grm", "--make-bK-sparse", "0.05"])
    java = [args.java, "-jar", jar, "gcta-tools"]
    report = dict(jar_sha256=sha(jar), verifier_sha256=sha(Path(__file__)), numpy=np.__version__,
                  executable_sha256=WINDOWS, libomp_sha256=LIBOMP, samples=512, variants=4096,
                  inputs={f.name: sha(f) for f in sorted(base.iterdir()) if not f.name.endswith(".log")},
                  cases={})
    for name, model, trait, maf, expected, count in [
            ("mixed", "FASTGWA_MLM", "middle", .01, 0, 4096),
            ("outside", "FASTGWA_MLM", "trait", .01, 0, 4096),
            ("linear", "FASTGWA_LINEAR", "middle", .13, 0, 3703),
            ("missing_calls", "FASTGWA_LINEAR", "middle", .01, 0, 4095),
            ("fallback", "FASTGWA_MLM", "noise", .01, 2, 4096)]:
        prefix = "miss" if name == "missing_calls" else "input"
        opts = ["--bfile", prefix, "--autosome-num", "22"]
        if model == "FASTGWA_MLM":
            opts += ["--grm-sparse", "sparse", "--fastGWA-mlm", "--seed", "2026"]
        else:
            opts.append("--fastGWA-lr")
        direct(name + "-original", opts + ["--pheno", trait, "--qcovar", "age", "--covar", "sex",
                                          "--maf", str(maf)])
        control = base / (name + "-original.fastGWA")
        req = make_request(exe, model, trait, name, maf)
        req["genotypes"] = {k: prefix + "." + k for k in ("bed", "bim", "fam")}
        write(base / (name + ".json"), req)
        run(base, [*java, "--request", name + ".json"], expected)
        dest = base / name
        status = read(dest / "analysis-status.json")
        require(status["results_admitted"] == (expected == 0), name + " admission")
        require(sha(control) == sha(dest / "worker/result.fastGWA"), name + " direct comparison")
        with control.open(encoding="ascii", newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        require(len(rows) == count, name + " count")
        result = dict(model=model, exit_code=expected, source_rows=count, table_sha256=sha(control))
        report["cases"][name] = result
        if expected:
            require("switched to linear regression" in status["error"] and
                    not (dest / "model-objects.json").exists(), "Check fallback handling")
            continue

        run(base, [*java, "--verify", name])
        obj = read(dest / "model-objects.json")
        fit = obj["quantitative_fit"]
        require(fit["model"] == model and fit["samples"] == 512, name + " model")
        require(obj["association_rows"] == count and
                len(obj["source_absent_markers"]) == 4096 - count, name + " markers")
        if name == "missing_calls":
            require(int(rows[0]["N"]) == 508 and obj["source_absent_markers"] == ["fv00002"],
                    "Check variant-level missing calls")
        if model == "FASTGWA_MLM":
            require(fit["gamma"] > 0 and fit["review_variance"] == (name == "outside"), name + " fit")
            if name == "outside":
                require("outside the usual range" in (dest / "WARNINGS.md").read_text(encoding="utf-8"),
                        "Inspect variance warnings")
        result.update(fit=fit, absent=4096-count, model_sha256=sha(dest / "model-objects.json"))
        replay = name + "-replay"
        write(base / (replay + ".json"), dict(schema_version=1, mode="REPLAY", analysis=name, out=replay))
        run(base, [*java, "--request", replay + ".json"])
        run(base, [*java, "--verify", replay])
        require(sha(control) == sha(base / replay / "worker/result.fastGWA"), name + " replay")
        result["replay_verified"] = True

    missing = make_request(base / "unavailable.exe", "FASTGWA_MLM", "middle", "skip")
    write(base / "skip.json", missing)
    run(base, [*java, "--request", "skip.json"], 3)
    require(not read(base / "skip/analysis-status.json")["results_admitted"] and
            "SKIP3" in (base / "skip/WARNINGS.md").read_text(encoding="utf-8"), "Missing-runtime warning")
    report["missing_runtime_exit"] = 3
    require(report["jar_sha256"] == sha(jar) and sha(exe) == WINDOWS and
            sha(exe.with_name("libomp.dll")) == LIBOMP, "Runtime changed during validation")
    write(base / "comparison.json", report)
    print("Verified four runs and replays, rejected model fallback and skipped unavailable runtime.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        if not args.jar.is_file():
            raise FileNotFoundError(args.jar)
        verify(args)
    except (FileNotFoundError, PermissionError, ImportError) as ex:
        print(f"SKIP3. {ex}. Restore Java, NumPy, the JAR and the pinned GCTA runtime. Use a new output.", file=sys.stderr)
        sys.exit(3)
    except Exception as ex:
        print(f"FAIL2. {ex}. Review original logs and inputs before retrying. No complete comparison.", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
