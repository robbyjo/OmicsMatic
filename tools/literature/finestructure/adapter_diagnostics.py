"""Check packaged failure states and validate already-published fineSTRUCTURE result files.

An existing authorized historical 0.0.2 executable demonstrates an actual upstream error with exit zero.
No 4.x executable is invoked. No participant identifiers are exported.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def execute(argv, cwd):
    return subprocess.run([str(a) for a in argv], cwd=cwd, text=True, capture_output=True, check=False)


PROBE = r'''package org.jlinalg.cli;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.FineStructurePosterior;
import com.google.gson.Gson;
public class AdapterCheck {
    public static void main(String[] args) throws Exception {
        var root = Path.of(args[0]);
        var base = "EastAsiaSimple.EMlinked";
        List<String> labels;
        try (var input = Files.newBufferedReader(root.resolve(base + ".chunkcounts.out"))) {
            labels = FineStructurePosterior.readCountsLabels(input);
        }
        var mcmc = FineStructureOutputs.mcmc(root.resolve(base + ".mcmc.xml"),labels,
            Map.of("burnin","100000","iterations","100000","thin","100"));
        var tree = FineStructureOutputs.tree(root.resolve(base + ".tree.xml"),labels);
        System.out.print(new Gson().toJson(Map.of("mcmc",mcmc,"tree",tree)));
    }
}'''


def check(jar, expected_hash, source, phase, scratch):
    digest = sha(jar)
    if digest != expected_hash:
        raise ValueError("The packaged implementation differs from --jar-sha256")
    base = source / "EastAsiaSimple.EMlinked"
    counts = Path(str(base) + ".chunkcounts.out")
    mcmc = Path(str(base) + ".mcmc.xml")
    tree = Path(str(base) + ".tree.xml")
    phase_inputs = [phase / "armenia-chr22.phase", phase / "armenia.ids", phase / "armenia-chr22.recomb"]
    before = {p: sha(p) for p in [counts, mcmc, tree, *phase_inputs]}
    java_probe = scratch / "AdapterCheck.java"
    java_probe.write_text(PROBE, encoding="utf-8")
    compiled = execute(["javac", "-proc:none", "-cp", jar, "-d", scratch, java_probe], scratch)
    if compiled.returncode:
        raise ValueError(compiled.stderr)
    import os
    observed = execute(["java", "-cp", str(scratch) + os.pathsep + str(jar), "org.jlinalg.cli.AdapterCheck", source], scratch)
    if observed.returncode:
        raise ValueError(observed.stderr)
    historical = json.loads(observed.stdout)
    assert historical["mcmc"]["saved_iterations"] == 1000
    assert historical["mcmc"]["individuals"] == historical["tree"]["newick_tips"] == 140
    assert historical["mcmc"]["last_saved_iteration"] == 99900
    # Only a copying count matrix exists in this release. The other chromosome-specific
    # painting products are intentionally absent for the missing-input test.
    prefixes = scratch / "released-prefix.txt"
    prefixes.write_text(str(base) + "\n", encoding="utf-8")
    paint = ["--phase", phase_inputs[0], "--ids", phase_inputs[1], "--recomb", phase_inputs[2]]
    absent = scratch / "intentionally-unavailable"
    cases = [
        ("paint-unavailable", "paint-original", paint, 3, "Missing original executable"),
        ("mcmc-unavailable", "mcmc-original", ["--counts", counts, "--burnin", "100000", "--iterations", "2000000", "--thin", "10000"], 3, "Missing original executable"),
        ("tree-unavailable", "tree-original", ["--counts", counts, "--mcmc", mcmc], 3, "Missing original executable"),
        ("combine-missing-input", "combine-original", ["--paintings", prefixes], 3, "regionchunkcounts"),
        ("conflicting-map", "paint-original", [*paint, "--unlinked", "true"], 2, "recombination map"),
        ("missing-em-parameter", "paint-original", [*paint, "--em-iterations", "10"], 2, "parameter(s) to estimate"),
        ("zero-thinning", "mcmc-original", ["--counts", counts, "--thin", "0"], 2, "thin must be in"),
        ("standalone-clock-seed", "paint-original", [*paint, "--seed", "42"], 2, "has no seed switch"),
        ("standalone-source-unavailable", "paint-original", paint, 3, "Missing original executable"),
        ("standalone-combiner-ids", "combine-original", ["--paintings", prefixes, "--ids", phase_inputs[1]], 2, "has no --ids flag"),
        ("unknown-release", "tree-original", ["--counts", counts, "--mcmc", mcmc], 2, "4.0.1 or 4.1.1"),
    ]
    outcomes = []
    for name, operation, arguments, expected, warning in cases:
        out = scratch / name
        release = {"unknown-release":"3.0.0","standalone-clock-seed":"chromopainterv2",
                   "standalone-source-unavailable":"chromopainterv2","standalone-combiner-ids":"chromocombine-0.0.4"}.get(name,"4.1.1")
        cp = execute(["java", "-jar", jar, "finestructure", operation, "--release", release, "--runtime-dir", absent,
                      *arguments, "--out", out], scratch)
        if cp.returncode != expected:
            raise ValueError(f"{name} unexpected exit {cp.returncode}: {cp.stderr[-1200:]}")
        status = json.loads((out / "analysis-status.json").read_text())
        message = (out / "WARNINGS.md").read_text()
        assert status["exit_code"] == expected and warning in message, (name, status, message)
        assert not any((out / file).exists() for file in ("mcmc.xml","tree.xml","combined.chunkcounts.out","paint.chunkcounts.out","products"))
        outcomes.append({"case": name, "operation": operation, "release": release, "exit": expected,
                         "status": status["status"], "recovery_text_found": True, "no_scientific_products": True})
    legacy = Path.home() / ".local/opt/omicsmatic/finestructure/0.0.2/bin/finestructure"
    malformed = scratch / "unmatched-donor.txt"
    malformed.write_text("(UnavailableDonor)\n", encoding="utf-8")
    direct = execute([legacy, "-m", "oMCMC","-X","-Y","-s","19","-x","5","-y","8","-z","2",counts,malformed,
                      scratch / "direct-error.xml"], scratch)
    assert direct.returncode == 0 and "ERROR: State creation error" in direct.stdout + direct.stderr
    assert not (scratch / "direct-error.xml").exists()
    protected = scratch / "historical-false-success"
    guarded = execute(["java","-jar",jar,"finestructure","mcmc-original","--release","0.0.2","--runtime-dir",legacy.parent,
                       "--counts",counts,"--initial-state",malformed,"--burnin","5","--iterations","8","--thin","2",
                       "--seed","19","--out",protected],scratch)
    assert guarded.returncode == 2 and not (protected / "mcmc.xml").exists()
    assert "Original process reported an error" in (protected / "WARNINGS.md").read_text()
    outcomes.append({"case":"historical-original-zero-exit-with-error","operation":"mcmc-original","release":"0.0.2",
                     "direct_original_exit":0,"direct_source_error":"State creation error: name not found!",
                     "exit":2,"status":"failed","recovery_text_found":True,"no_scientific_products":True})
    # Alternate architectures and compiler switches legitimately change the ELF digest.
    # Rebuild unchanged, already-authorized source; all transient products stay in scratch.
    import shutil
    cp_source = Path.home()/".local/opt/omicsmatic/chromopainterv2/8431f656/source/ChromoPainterv2.c"
    alt = scratch/"alternative-installation"
    (alt/"source").mkdir(parents=True)
    (alt/"bin").mkdir()
    restored = alt/"source/ChromoPainterv2.c"
    shutil.copyfile(cp_source,restored)
    assert sha(restored) == "f5181e4827f3b9931f881bf13ae632ba7e41c664f7a24dadd079eff4ae7578d3"
    altbin = alt/"bin/ChromoPainterv2"
    compiled = execute(["gcc","-O1","-o",altbin,restored,"-lm","-lz"],scratch)
    assert compiled.returncode == 0, compiled.stderr
    alt_digest = sha(altbin)
    assert alt_digest != "5c10bf0a260b562c20883f762911e4689d3b5174356aedb7cc1fecca51760fa3"
    recipe = {"source_commit":"8431f656c9074459a6c5c51939b3b269887ace69","source_sha256":sha(restored),"executable_sha256":alt_digest}
    receipt = alt/"ORIGINAL-BUILD.json"
    receipt.write_text(json.dumps(recipe),encoding="utf-8")
    common = ["java","-jar",jar,"finestructure","paint-original","--release","chromopainterv2",
              "--runtime-dir",alt,*paint,"--recipient-first","1","--recipient-last","1","--samples","0"]
    qualified = scratch/"alternative-paint"
    normal = execute([*common,"--out",qualified],scratch)
    assert normal.returncode == 0, normal.stderr
    assert (qualified/"paint.chunkcounts.out").is_file() and (qualified/"paint.EMprobs.out").is_file()
    assert len((qualified/"paint.chunkcounts.out").read_text().splitlines()) == 2
    with (qualified/"paint.chunkcounts.out").open() as inp:
        assert len(inp.readline().split()) == 37
    outcomes.append({"case":"alternate-compiler-pinned-source","operation":"paint-original","release":"chromopainterv2",
                     "exit":0,"status":"completed","binding":"local-build-receipt","recipients":1,"donors":36,
                     "em_trajectories":1,"source_unchanged":True,"source_sha256":sha(restored),"compiler_flag":"-O1"})
    recipe["executable_sha256"] = "0"*64
    receipt.write_text(json.dumps(recipe),encoding="utf-8")
    mismatch = scratch/"alternate-receipt-mismatch"
    skipped = execute([*common,"--out",mismatch],scratch)
    assert skipped.returncode == 3 and not (mismatch/"paint.chunkcounts.out").exists()
    assert "receipt and local release bytes differ" in (mismatch/"WARNINGS.md").read_text()
    outcomes.append({"case":"alternate-compiler-mismatched-receipt","operation":"paint-original","release":"chromopainterv2",
                     "exit":3,"status":"skipped","recovery_text_found":True,"no_scientific_products":True})
    assert before == {p: sha(p) for p in before}
    return {"status": "PASS", "producer_sha256": digest, "producer_bytes": jar.stat().st_size,
            "scope": "Readback of genuine author-published saved MCMC and tree plus typed normal-entry diagnostics. One direct historical error run contrasts with its packaged status. One independently compiled, unchanged standalone ChromoPainterv2 runs for one recipient. No 4.x executable runs here.",
            "direct_published_outputs": historical, "cases": outcomes,
            "source_haplotypes": {"study": "P180", "chromosome": 22, "samples": 36, "haplotypes": 72, "markers": 12423,
                                  "use": "one empirical recipient for independent local-build receipt qualification and other missing-runtime checks"},
            "input_checksums_stable": True, "author_result_sha256": {p.name: before[p] for p in (counts,mcmc,tree)}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("jar", "public-data", "phase", "work", "out"):
        parser.add_argument("--"+flag, type=Path, required=True)
    parser.add_argument("--jar-sha256", required=True)
    args = parser.parse_args()
    args.work.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=args.work.resolve()) as tmp:
        report = check(args.jar.resolve(), args.jar_sha256, args.public_data.resolve(), args.phase.resolve(), Path(tmp))
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
