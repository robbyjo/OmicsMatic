/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class AncIbdCli {
    private AncIbdCli() {}
    private static final String SETUP = "Select a Python interpreter with original ancIBD 0.5 and its compiled dependencies using --python or OMICSMATIC_ANCIBD_PYTHON.";
    private static final String HELP = """
            ancibd pair --hdf5 FILE.h5 --chrom 1..22 --iid1 FIRST --iid2 SECOND --out NEW_DIRECTORY
                [--python PYTHON] [--af-column variants/AF_SAMPLE | variants/AF_ALL | default | in-sample]
                [--min-cm 8] [--cutoff-post 0.99] [--max-gap 0.0075]
                [--ibd-in 1] [--ibd-out 10] [--ibd-jump 400] [--max-sites 2000000] [--timeout-seconds 3600]
            Runs original ancIBD 0.5's five-state HMM on phased diploid GT, GP and a genetic map in Morgans.
            Use a prepared local HDF5 containing a single autosome. Results go to results/segments.tsv.
            ancibd summarize --help lists the native length and marker-density summary options.
            """;
    private static final Set<String> OPTIONS = Set.of("hdf5","chrom","iid1","iid2","out","python","af-column",
        "min-cm","cutoff-post","max-gap","ibd-in","ibd-out","ibd-jump","max-sites","timeout-seconds");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("summarize")) return AncIbdSummary.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("pair")) throw new IOException("Expected pair or summarize");
            var opts = options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            required(opts, "out");
            String a = required(opts, "iid1"), b = required(opts, "iid2");
            if (a.equals(b) || a.chars().anyMatch(Character::isISOControl) || b.chars().anyMatch(Character::isISOControl))
                throw new IOException("Require two distinct nonempty IIDs without control characters");
            Path hdf5 = Path.of(required(opts, "hdf5")).toAbsolutePath().normalize();
            int ch = integer(opts, "chrom", 0, 1, 22), max = integer(opts, "max-sites", 2_000_000, 2, 20_000_000);
            int timeout = integer(opts, "timeout-seconds", 3600, 1, 86400);
            var settings = new ArrayList<String>(List.of("--hdf5", hdf5.toString(), "--chrom", Integer.toString(ch),
                "--iid1", a, "--iid2", b, "--max-sites", Integer.toString(max), "--af", opts.getOrDefault("af-column", "variants/AF_SAMPLE")));
            for (String key : List.of("min-cm","cutoff-post","max-gap","ibd-in","ibd-out","ibd-jump")) {
                double fallback = switch (key) {
                    case "min-cm" -> 8.0;
                    case "cutoff-post" -> .99;
                    case "max-gap" -> .0075;
                    case "ibd-in" -> 1;
                    case "ibd-out" -> 10;
                    default -> 400;
                };
                double value = number(opts, key, fallback);
                if (value < 0 || key.equals("cutoff-post") && value > 1) throw new IOException("Invalid --" + key);
                settings.add("--" + key);
                settings.add(Double.toString(value));
            }
            int[] code = {2};
            externalTransaction(opts, "ancibd-pair", (dest, manifest) -> {
                Path work = Files.createDirectory(dest.resolve("work"));
                Path products = Files.createDirectory(work.resolve("products"));
                var notes = new ArrayList<String>();
                try {
                    Path python = python(opts);
                    if (python == null) { code[0] = 3; notes.add("SKIP3. " + SETUP); }
                    else {
                        if (!Files.isRegularFile(hdf5)) throw new IOException("Missing HDF5 input: " + hdf5);
                        manifest.put("hdf5_sha256", hash(hdf5));
                        manifest.put("ancibd_source_release", "0.5");
                        manifest.put("source_archive_sha256", "3a28d083197f39b2179c4cfeac5701958119778d756e4140ae6b281501ec281f");
                        Path script = work.resolve("ancibd_pair.py");
                        try (var stream = AncIbdCli.class.getResourceAsStream("ancibd_pair.py")) {
                            if (stream == null) throw new IOException("Packaged ancIBD bridge missing");
                            Files.copy(stream, script);
                        }
                        var command = new ArrayList<>(List.of(python.toString(), "-B", script.toString()));
                        command.addAll(settings);
                        command.addAll(List.of("--products", products.toString()));
                        Path log = dest.resolve("ancibd.log");
                        int status = invoke(command, work, log, timeout);
                        if (status == 0) {
                            if (!Files.isRegularFile(products.resolve("segments.tsv")) || !Files.isRegularFile(products.resolve("run.tsv")))
                                throw new IOException("Original program returned no complete output");
                            notes.addAll(Files.readAllLines(products.resolve("warnings.txt"), StandardCharsets.UTF_8));
                            Files.delete(products.resolve("warnings.txt"));
                            Files.move(products, dest.resolve("results"));
                            code[0] = 0;
                        } else {
                            code[0] = status == 3 ? 3 : 2;
                            notes.add((code[0] == 3 ? "SKIP3. " + SETUP : "FAIL2. Verify the input axes, AF and map and inspect ancibd.log.") + "\n" + tail(log));
                        }
                    }
                } catch (AccessDeniedException denied) {
                    code[0] = 3; notes.add("SKIP3. Select readable input and an executable Python in a writable location. " + denied);
                } catch (IOException | IllegalArgumentException failure) {
                    code[0] = 2; notes.add("FAIL2. " + failure.getMessage() + " Correct the input or settings and rerun in a new directory.");
                } finally { PredictDbTraining.remove(work); }
                manifest.put("analysis_status", code[0] == 0 ? "completed" : code[0] == 3 ? "skipped" : "failed");
                if (!notes.isEmpty()) {
                    String report = "# ancIBD warnings and required actions\n\n" + String.join("\n\n", notes) + "\n";
                    Files.writeString(dest.resolve("WARNINGS.md"), report);
                    err.print(report);
                }
            });
            if (code[0] == 0) out.println("Original ancIBD results: " + Path.of(opts.get("out"), "results"));
            return code[0];
        } catch (InterruptedException interrupted) {
            Thread.currentThread().interrupt();
            err.println("FAIL2 ancIBD interrupted. Rerun in a new directory.");
        } catch (Exception failure) {
            err.println("FAIL2 ancIBD. " + failure.getMessage() + " Use ancibd pair --help.");
        }
        return 2;
    }

    private static Path python(Map<String, String> options) {
        String value = options.getOrDefault("python", System.getenv("OMICSMATIC_ANCIBD_PYTHON"));
        Path candidate = value == null || value.isBlank()
            ? Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "ancibd", "0.5", "bin", "python")
            : Path.of(value);
        return Files.isRegularFile(candidate) && Files.isExecutable(candidate) ? candidate.toAbsolutePath().normalize() : null;
    }

    private static int invoke(List<String> command, Path work, Path log, int timeout) throws IOException, InterruptedException {
        var builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        for (String key : List.of("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS")) builder.environment().put(key, "1");
        builder.environment().put("MPLCONFIGDIR", work.toString());
        Process process = builder.start();
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("ancIBD exceeded --timeout-seconds. Inspect ancibd.log and consider a longer timeout");
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }

    private static String tail(Path path) throws IOException {
        try (var log = new RandomAccessFile(path.toFile(), "r")) {
            byte[] suffix = new byte[(int)Math.min(2048, log.length())];
            log.seek(log.length() - suffix.length);
            log.readFully(suffix);
            return new String(suffix, StandardCharsets.UTF_8).strip();
        }
    }
}
