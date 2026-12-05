/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

final class EcaviarCli {
    private static final String REV = "135b58baffac92b5e9b45f8db78315a9b4d713bc";
    private static final String ARCHIVE = "1cd0dea53a07ce59475de9d47c9e8e9f165c52798976d144e476b4e28a02e357";
    private static final String QUALIFIED_LINUX = "edf1f484ec191a9244324142c70881fb36427e8b3b882dd9aa3c3c44f3935807";
    private static final String SETUP = "Build the pinned eCAVIAR with tools/literature/ecaviar/install.py on a supported host, then select its bin/eCAVIAR with --executable.";
    private static final String ID_WARNING = "Only variant IDs and row order were checked. The input contains no independent allele metadata. Verify that Z and signed LD use the same coded alleles within each study before interpreting the result.";
    private static final List<String> INPUTS = List.of("gwas-z", "gwas-ld", "gwas-ld-variants", "qtl-z", "qtl-ld", "qtl-ld-variants");
    private static final Set<String> OPTIONS = Set.of("gwas-z", "gwas-ld", "gwas-ld-variants", "qtl-z", "qtl-ld",
            "qtl-ld-variants", "alignment", "max-causal", "rho", "executable", "timeout-seconds", "out");
    private static final String HELP = """
            ecaviar --gwas-z Z1 --gwas-ld LD1 --gwas-ld-variants AXIS1
                    --qtl-z Z2 --qtl-ld LD2 --qtl-ld-variants AXIS2 --out NEW_DIRECTORY
                    [--alignment alleles|ids] [--max-causal 2] [--rho 0] [--timeout-seconds SECONDS]
                    [--executable /path/to/eCAVIAR]
            One locus. Default allele-aware Z header: rsid chromosome position allele1 allele2 z.
            Each LD axis uses the same header without z. allele1 is the signed effect/dosage allele.
            --alignment ids accepts original headerless ID/Z files and single-column LD ID lists.
            Use signed correlation matrices, identical variant order and commensurate genomic coordinates.
            --rho controls the original set-selection probability. Its source default of zero selects one top variant.
            The original program reports per-trait sets, posteriors, causal-count histograms and per-variant CLPP.
            See docs/ecaviar.md for harmonization, outputs and interpretation.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = options(args, OPTIONS);
            for (String input : INPUTS) required(opts, input);
            int[] code = {0};
            externalTransaction(opts, "ecaviar", (directory, manifest) -> {
                Path work = Files.createDirectory(directory.resolve("work"));
                Path raw = work.resolve("upstream");
                List<String> warnings = new ArrayList<>();
                try {
                    Path binary = runtime(opts);
                    if (binary == null || !qualified(binary)) {
                        code[0] = 3;
                        warnings.add("SKIPPED. The pinned eCAVIAR runtime is unavailable or its build could not be verified. " + SETUP);
                    } else {
                        manifest.put("source_commit", REV);
                        manifest.put("executable_sha256", hash(binary));
                        fit(opts, binary, work, raw, manifest, warnings);
                        Files.move(raw, directory.resolve("results"));
                    }
                } catch (IOException | IllegalArgumentException failure) {
                    code[0] = 2;
                    warnings.add("ERROR. " + failure.getMessage() + " Correct the reported input or execution problem and rerun in a fresh output directory.");
                    if (Files.isDirectory(raw)) Files.move(raw, directory.resolve("diagnostics"));
                } finally {
                    PredictDbTraining.remove(work);
                }
                manifest.put("analysis_status", code[0] == 0 ? "completed" : code[0] == 3 ? "skipped" : "failed");
                if (!warnings.isEmpty()) {
                    String message = "# eCAVIAR warnings and required action\n\n" + String.join("\n\n", warnings) + "\n";
                    Files.writeString(directory.resolve("WARNINGS.md"), message);
                    err.print(message);
                }
            });
            if (code[0] == 0) out.println("eCAVIAR results written to " + Path.of(opts.get("out"), "results"));
            return code[0];
        } catch (InterruptedException interrupted) {
            Thread.currentThread().interrupt();
            err.println("ERROR. eCAVIAR interrupted. Rerun in a fresh output directory.");
        } catch (Exception failure) {
            err.println("ERROR. " + failure.getMessage());
        }
        return 2;
    }

    private static Path runtime(Map<String, String> opts) {
        String selected = opts.getOrDefault("executable", System.getenv("ECAVIAR_EXECUTABLE"));
        if (selected != null) return Path.of(selected).toAbsolutePath().normalize();
        Path standard = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "ecaviar", "135b58b", "bin", "eCAVIAR");
        if (Files.isExecutable(standard)) return standard;
        for (String part : System.getenv().getOrDefault("PATH", "").split(java.io.File.pathSeparator)) {
            if (part.isBlank()) continue;
            Path candidate = Path.of(part, "eCAVIAR");
            if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return candidate.toAbsolutePath();
        }
        return null;
    }

    private static boolean qualified(Path executable) throws IOException {
        if (!Files.isRegularFile(executable) || !Files.isExecutable(executable)) return false;
        String digest = hash(executable);
        if (QUALIFIED_LINUX.equals(digest)) return true;
        Path prefix = executable.getParent().getParent();
        if (prefix == null) return false;
        Path lock = prefix.resolve("RUNTIME.json");
        if (!Files.isRegularFile(lock)) return false;
        Object parsed = new Yaml(new SafeConstructor(new LoaderOptions())).load(Files.readString(lock));
        return parsed instanceof Map<?, ?> profile && REV.equals(profile.get("source_commit"))
                && ARCHIVE.equals(profile.get("source_archive_sha256")) && digest.equals(profile.get("executable_sha256"));
    }

    private static void fit(Map<String, String> opts, Path binary, Path work, Path raw,
                            Map<String, Object> manifest, List<String> warnings) throws Exception {
        String mode = opts.getOrDefault("alignment", "alleles");
        if (!Set.of("alleles", "ids").contains(mode)) throw new IOException("Choose --alignment alleles or ids.");
        boolean annotated = mode.equals("alleles");
        if (!annotated) warnings.add(ID_WARNING);
        Map<String, Path> copies = new LinkedHashMap<>();
        Map<String, String> hashes = new LinkedHashMap<>();
        for (String key : INPUTS) {
            Path original = Path.of(required(opts, key));
            if (!Files.isRegularFile(original)) throw new IOException("Missing --" + key + " file " + original);
            Path copy = work.resolve(key + (original.toString().endsWith(".gz") ? ".gz" : ".input"));
            Files.copy(original, copy);
            copies.put(key, copy);
            hashes.put(key, hash(copy));
        }
        manifest.put("input_sha256", hashes);
        List<FinemapTables.Variant> axis = null;
        List<String> cmd = new ArrayList<>(List.of(binary.toString()));
        for (String trait : List.of("gwas", "qtl")) {
            Path z = work.resolve(trait + ".z"), ld = work.resolve(trait + ".ld");
            var current = EcaviarInputs.study(copies.get(trait + "-z"), copies.get(trait + "-ld-variants"),
                    copies.get(trait + "-ld"), annotated, z, ld);
            if (axis == null) axis = current;
            else EcaviarInputs.sameAxis(axis, current, "GWAS and QTL");
            manifest.put(trait + "_ld_spectrum", EcaviarInputs.spectrum(ld, current.size(), trait, warnings));
            cmd.addAll(List.of("-z", z.toString(), "-l", ld.toString()));
        }
        int cap = integer(opts, "max-causal", Math.min(2, axis.size()), 1, axis.size());
        double rho = number(opts, "rho", 0.0);
        if (rho < 0 || rho >= 1) throw new IOException("--rho must be in [0, 1) for the original cumulative set-selection loop.");
        int timeout = integer(opts, "timeout-seconds", Integer.MAX_VALUE, 1, Integer.MAX_VALUE);
        cmd.addAll(List.of("-o", "ecaviar", "-c", Integer.toString(cap), "-r", Double.toString(rho), "-f", "1"));
        manifest.put("alignment", mode);
        manifest.put("variants", axis.size());
        manifest.put("max_causal", cap);
        manifest.put("rho", rho);
        Files.createDirectory(raw);
        process(cmd, raw, timeout);
        EcaviarResults.summarize(raw, axis.stream().map(FinemapTables.Variant::rsid).toList(), cap, warnings);
    }

    private EcaviarCli() {}
}
