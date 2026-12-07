"""Verify the packaged Tracer summary against estimates computed by three original binaries."""
import argparse
from collections import Counter
import concurrent.futures
import json
import math
from pathlib import Path
import subprocess

from original_cases import digest, JARS, read, RELEASES, TRACE_SHA256


def normalized_chain(spec, name):
    if name == "Combined":
        return "combined"
    return "chain" + str([Path(p).name for p in spec["inputs"]].index(name) + 1)


def compare(case, source, native, spec, version):
    orig = read(source / "summary.tsv")
    rows = read(native / "summary.tsv")
    obs = {(row["chain"], row["parameter"]): row for row in rows}
    gates = {(r["chain"], r["parameter"]): r for r in read(native / "ess-check.tsv")}
    assert len(obs) == len(rows) == len(gates)
    streams = {}
    for d in read(source / "chains.tsv"):
        key = normalized_chain(spec, d["chain"])
        streams[key] = dict(retained=int(d["kept"]), burnin_states=int(d["burnin_states"]),
                            discarded=int(d["burnin_samples"]), step=int(d["step"]),
                            original_parameters=0, strict_ess_over_200=0)
    for d in read(native / "chains.tsv"):
        old = streams[d["chain"]]
        for k in ("retained", "burnin_states", "discarded", "step"):
            assert int(d[k]) == old[k], (case, k, old, d)
        assert digest(Path(d["path"])) == d["sha256"]
    expected_keys = set()
    checked, identical = Counter(), Counter()
    differences = Counter()
    omitted_source_category = None
    undefined_fields = Counter()
    def numeric(k, a, b):
        a, b = float(a), float(b)
        assert math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=2e-12, abs_tol=2e-12), (case,version,k,a,b)
        checked[k] += 1
        identical[k] += int(a == b)
        differences[k] = max(differences[k], abs(a-b))
    for direct in orig:
        chain, param, kind = normalized_chain(spec, direct["chain"]), direct["parameter"], direct["type"]
        streams[chain]["original_parameters"] += 1
        if case == "different_codebooks" and chain == "combined" and kind == "CATEGORICAL":
            assert (chain, param) not in obs
            omitted_source_category = param
            continue
        expected_keys.add((chain, param))
        row = obs[(chain, param)]
        assert row["type"] == kind and row["n"] == direct["n"]
        constant = row["status"] == "constant"
        if constant: assert kind != "CATEGORICAL" and float(direct["min"]) == float(direct["max"])
        else: assert row["status"] == "ok"
        for name, raw in direct.items():
            if name in ("chain","parameter","type","n"): continue
            if name == "mode":
                assert row[name] == (raw or "NA")
                continue
            if kind == "CATEGORICAL" and name not in ("mode_count","mode_probability"):
                assert row[name] == "NA"; undefined_fields["categorical"] += 1
            elif constant and name not in ("mean","min","max","sd","variance","stderr_mean"):
                assert row[name] == "NA"; undefined_fields["constant"] += 1
            elif not raw or raw in ("NaN","-Infinity","Infinity"):
                assert row[name] == "NA", (case, param, name, raw, row[name])
            else:
                numeric(name, raw, row[name])
        criterion = gates[(chain,param)]
        assert float(criterion["threshold"]) == 200
        score = float(direct["ess"])
        expected = "NA" if constant or not math.isfinite(score) else str(score > 200).lower()
        assert criterion["strictly_greater"] == expected
        if expected == "true":
            streams[chain]["strict_ess_over_200"] += 1
        if param in ("posterior", "TreeHeight", "Tree.height", "alternating"):
            streams[chain].setdefault("original_numerical_examples", {})[param] = {
                k:float(direct[k]) for k in ("mean", "hpd_low", "hpd_high", "act", "ess")}
    assert expected_keys == set(obs)
    freqs = read(source / "frequencies.tsv")
    actual = read(native / "frequencies.tsv")
    lookup = {(r["chain"],r["parameter"],r["value"]):r for r in actual}
    checked_levels = categorical_credits = 0
    for old in freqs:
        chain, param = normalized_chain(spec, old["chain"]), old["parameter"]
        if omitted_source_category == param and chain == "combined": continue
        rec = lookup.pop((chain,param,old["value"]))
        assert rec["count"] == old["count"]
        numeric("category_probability", old["probability"], rec["probability"])
        if obs[(chain,param)]["type"] == "CATEGORICAL":
            assert rec["credible95"] == old["credible_set"]
            categorical_credits += 1
        else: assert rec["credible95"] == "NA"
        checked_levels += 1
    assert not lookup
    if omitted_source_category:
        assert "codebooks differ" in (native / "WARNINGS.md").read_text()
    return dict(chains=streams, original_rows=len(orig), native_rows=len(rows),
                numeric_values_checked=sum(checked.values()), exact_values=sum(identical.values()),
                maximum_absolute_difference=max(differences.values(), default=0),
                checked_per_field=dict(checked), max_error_per_field=dict(differences),
                counts_and_paper_gate_matched=True, frequency_rows_checked=checked_levels,
                categorical_credible_labels_checked=categorical_credits,
                explicitly_unreported_fields=dict(undefined_fields),
                combined_category_omitted_for_conflicting_codes=omitted_source_category)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ["source_results", "jar", "out", "receipt"]:
        ap.add_argument(name, type=Path)
    a = ap.parse_args()
    base, jar, out = a.source_results.resolve(), a.jar.resolve(), a.out.resolve()
    jar_sha = digest(jar)
    out.mkdir()
    cases = json.loads((base / "cases.json").read_text())
    public_inputs = {Path(cases[label]["inputs"][0]) for label in ("short","long","updated")}
    assert {p.name:digest(p) for p in public_inputs} == TRACE_SHA256
    def run(item):
        label, spec = item
        target = out / label
        args = ["java","-XX:ActiveProcessorCount=2","-Xmx512m","-jar",str(jar),"tracer","summarize"]
        if len(spec["inputs"]) == 1:
            args += ["--log", spec["inputs"][0]]
        else:
            table = out / (label + "-list.txt")
            table.write_text("\n".join(spec["inputs"]) + "\n")
            args += ["--logs", str(table), "--combine", "true"]
        if spec["burnin"] != "default": args += ["--burnin-states", spec["burnin"]]
        args += ["--ess-threshold","200","--out",str(target)]
        proc = subprocess.run(args, capture_output=True, text=True)
        (out / (label + "-console.txt")).write_text(proc.stdout + proc.stderr)
        return label, proc.returncode
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        codes = dict(pool.map(run, cases.items()))
    data = dict(status="PASS", jar_sha256=jar_sha, releases={}, cases=list(cases),
                public_source_input_sha256=TRACE_SHA256,
                paper_criterion="ESS strictly greater than 200", governed_study_chain_acquired=False,
                p041_historical_convergence_verified=False)
    for version in RELEASES:
        results = {}
        for case, spec in cases.items():
            direct = base / (version + "-" + case)
            native = out / case
            if spec["expected_error"]:
                assert spec["expected_error"] in (direct / "stderr.txt").read_text()
                assert codes[case] == 2 and not (native / "summary.tsv").exists()
                results[case] = dict(original_rejected=True, native_exit=2, reason="different sampling steps")
            else:
                assert codes[case] == 0, (case,codes[case])
                results[case] = compare(case, direct, native, spec, version)
        constant = next(r for r in read(base / (version + "-discrete") / "summary.tsv")
                        if r["parameter"] == "constant_real")
        data["releases"][version] = dict(original_jar_sha256=JARS[version], cases=results,
            constant_trace_original_values={k:constant[k] for k in ("mean","median","act","ess","geometric_mean")})
    assert all((s["cases"]["strict200"]["chains"]["chain1"]["strict_ess_over_200"] == 0 and
               float(read(base / (v + "-strict200") / "summary.tsv")[0]["ess"]) == 200)
               for v,s in data["releases"].items())
    assert digest(jar) == jar_sha
    with a.receipt.open("x") as f:
        f.write(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
