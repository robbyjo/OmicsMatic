/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the original msprime Python simulator on a declarative demographic model. */
final class MsprimeCli {
    private MsprimeCli() {}

    private static final String WORKER = "/org/jlinalg/msprime/simulate.py";
    private static final String VERSION = "1.3.4";
    private static final Set<String> OPTIONS = Set.of("model", "python", "runtime-version", "timeout-seconds", "out");
    private static final String HELP = """
            msprime simulate-original --model MODEL.json --runtime-version 1.3.4 --out NEW_DIRECTORY
                [--python /path/to/venv/bin/python] [--timeout-seconds 86400]
            Run original msprime 1.3.4 and tskit 1.0.0 using named populations, demographic events and sampled individuals.
            Use bases for sequence length, per-base per-generation rates, and generations backwards for demographic times.
            MODEL.json requires populations, samples, sequence_length, recombination_rate and ancestry_seed.
            Optional events, migration_rates, ancestry_models, replicates and mutations are documented in the msprime guide.
            Outputs include genuine replicate-000001.trees files, replicates.tsv, runtime.json and the exact model.json.
            Install both packages in the selected Python environment. Missing dependencies give exit 3. Invalid models
            and simulation errors give exit 2. See WARNINGS.md and upstream.log, then retry in a fresh output directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.print(HELP);
            return 0;
        }
        if (!args[0].equals("simulate-original")) {
            err.println("FAIL2. Unknown operation. See msprime --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("msprime", "simulate-original", options, out, err,
                    (work, manifest, warnings) -> simulate(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See msprime --help.");
            return 2;
        }
    }

    private static void simulate(Map<String, String> options, Path work, Map<String, Object> manifest,
                                 List<String> warnings) throws Exception {
        String version = FollowupSupport.required(options, "runtime-version");
        if (!VERSION.equals(version)) {
            throw new IOException("Choose the verified --runtime-version " + VERSION);
        }
        Path input = Path.of(FollowupSupport.required(options, "model")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !Files.isReadable(input)) {
            throw new VariantScoreAnalysis.Unavailable("Restore the readable JSON demographic model at " + input);
        }
        String python = FollowupSupport.executable(options.getOrDefault("python",
                System.getProperty("os.name").startsWith("Windows") ? "python" : "python3"));
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        Path model = Files.copy(input, work.resolve("model.json"));
        Path worker = work.getParent().resolve("runtime-worker.py");
        Path log = work.getParent().resolve("upstream.log");
        try (var source = MsprimeCli.class.getResourceAsStream(WORKER)) {
            if (source == null) {
                throw new IOException("Rebuild the OmicsMatic JAR with the msprime worker resource");
            }
            Files.copy(source, worker);
        }
        manifest.put("upstream_distribution", "msprime");
        manifest.put("required_msprime", version);
        manifest.put("required_tskit", "1.0.0");
        manifest.put("model_sha256", FollowupSupport.hash(model));
        manifest.put("worker_sha256", FollowupSupport.hash(worker));
        manifest.put("python", python);
        try {
            var command = List.of(python, "-I", "-B", worker.toAbsolutePath().toString(), version,
                    model.toAbsolutePath().toString(), work.toAbsolutePath().toString());
            Process process;
            try {
                process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(log.toFile()).start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Cannot launch the selected Python interpreter. Supply --python with its executable path");
            }
            int exit;
            try {
                if (!process.waitFor(timeout, TimeUnit.SECONDS)) {
                    throw new IOException("Simulation timed out. Review model size and --timeout-seconds");
                }
                exit = process.exitValue();
            } finally {
                if (process.isAlive()) {
                    process.destroyForcibly();
                    process.waitFor();
                }
            }
            String last = "";
            try (var lines = Files.newBufferedReader(log)) {
                for (String line; (line = lines.readLine()) != null;) {
                    if (line.startsWith("WARNING. ")) {
                        warnings.add(line.substring("WARNING. ".length()));
                    }
                    if (!line.isBlank()) {
                        last = line.strip();
                    }
                }
            }
            if (exit == 3) {
                throw new VariantScoreAnalysis.Unavailable(last + ". See upstream.log");
            }
            if (exit != 0) {
                throw new IOException("msprime exited " + exit + ". " + last + ". See upstream.log");
            }
            if (!Files.isRegularFile(work.resolve("runtime.json")) ||
                    !Files.isRegularFile(work.resolve("replicates.tsv")) ||
                    !Files.isRegularFile(work.resolve("replicate-000001.trees"))) {
                throw new IOException("Missing completed tree-sequence products. Inspect upstream.log");
            }
        } finally {
            Files.deleteIfExists(worker);
        }
    }
}
