/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Execute the verified P154 conversion function on the authors' Zarr, NPY, Parquet and GTF formats. */
final class BgenDeepRvatOriginal {
    static final String HELP = """
            bgen-writer deeprvat-original --burdens scores.zarr --genes genes.npy
              --samples burden_samples.zarr --xy PHENOTYPE_XY_DIR --metadata gene_ids.parquet
              --gtf genes.gtf.gz --source associate.py --out NEW
              [--python PYTHON] [--repeat N|mean] [--timeout-seconds SECONDS]
              XY must contain sample_ids.zarr, x.zarr and y.zarr. Supply the unmodified
              paper-deposit or v1.0.0 associate.py. For the July deposit choose a nonnegative
              repeat or mean. The v1.0.0 default selects the final repeat (-1).
              Output includes pseudovariants.bgen, its Oxford sample file and provenance.
              See docs/literature/bgen-python/ZARR.md for installation and restoration.
            """;
    private static final List<String> INPUTS = List.of("burdens", "genes", "samples", "xy", "metadata", "gtf", "source");
    private static final Set<String> OPTIONS = Set.of("burdens", "genes", "samples", "xy", "metadata", "gtf",
            "source", "out", "python", "repeat", "timeout-seconds");

    private BgenDeepRvatOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("-h", "--help", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("bgen-writer", "deeprvat-original", options, out, err,
                    (dir, manifest, warnings) -> convert(options, dir, manifest));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See bgen-writer deeprvat-original --help.");
            return 2;
        }
    }

    private static void convert(Map<String,String> options, Path out, Map<String,Object> manifest) throws Exception {
        String repeat = options.getOrDefault("repeat", "-1");
        if (!repeat.equals("mean") && !repeat.matches("-?[0-9]+"))
            throw new IllegalArgumentException("Choose mean or an integer repeat index (negative indices count from the end)");
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 7200, 1, 604800);
        String interpreter = options.getOrDefault("python", System.getenv().getOrDefault("BGEN_PYTHON", "python3"));
        if (interpreter.contains("/") || interpreter.contains("\\")) interpreter = Path.of(interpreter).toAbsolutePath().toString();
        Path driver = out.resolve("deeprvat_conversion.py");
        try (var stream = BgenDeepRvatOriginal.class.getResourceAsStream("/org/jlinalg/cli/bgen/deeprvat_conversion.py")) {
            if (stream == null) throw new IOException("Rebuild the JAR with its DeepRVAT conversion resource");
            Files.copy(stream, driver);
        }
        var command = new ArrayList<>(List.of(interpreter, "-I", "-B", driver.toAbsolutePath().toString(), "--repeat", repeat));
        for (String key : INPUTS) {
            Path input = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
            if (!Files.exists(input)) throw new VariantScoreAnalysis.Unavailable("Restore --" + key + " input " + input);
            command.add("--" + key);
            command.add(input.toString());
        }
        Path log = out.resolve("original.log");
        Process child;
        try {
            child = new ProcessBuilder(command).directory(out.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Supply --python pointing to the P154 runtime described in ZARR.md");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("P154 conversion timed out. Increase --timeout-seconds");
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
            }
            Files.deleteIfExists(driver);
        }
        if (child.exitValue() != 0) {
            String message;
            try (var channel = Files.newByteChannel(log)) {
                int count = (int) Math.min(channel.size(), 2000);
                channel.position(channel.size() - count);
                ByteBuffer tail = ByteBuffer.allocate(count);
                while (tail.hasRemaining() && channel.read(tail) > 0) { }
                message = StandardCharsets.UTF_8.decode(tail.flip()).toString().strip();
            }
            if (child.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(message);
            throw new IOException("P154 conversion failed. " + message);
        }
        for (String file : List.of("pseudovariants.bgen", "pseudovariants.sample", "conversion.json")) {
            if (!Files.isRegularFile(out.resolve(file)) || Files.size(out.resolve(file)) == 0)
                throw new IOException("Original conversion did not create " + file);
        }
        manifest.put("source_workflow", "DeepRVAT make_regenie_input_ (source edition and digest in conversion.json)");
        manifest.put("repeat_selection", repeat);
        manifest.put("conversion_metadata", "conversion.json");
    }
}
