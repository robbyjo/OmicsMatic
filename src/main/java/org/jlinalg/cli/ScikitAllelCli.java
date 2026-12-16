/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Local VCF conversion and partial access to scikit-allel HDF5 datasets. */
final class ScikitAllelCli {
    private ScikitAllelCli() { }

    static final String WORKER = "/org/jlinalg/scikitallel/convert.py";
    static final String VERSION = "1.2.1";
    private static final Set<String> OPTIONS = Set.of("vcf", "out", "samples", "fields", "region", "group",
            "chunk-length", "chunk-width", "buffer-size", "compression", "alt-number", "numbers", "types", "runtime-version", "python", "timeout-seconds");
    private static final String HELP = """
            scikit-allel convert-original --vcf FILE.vcf[.gz] --out NEW
                [--fields variants/CHROM,variants/POS,calldata/GT,calldata/GP,samples]
                [--samples NAMES.txt] [--region CHR:START-END] [--group /]
                [--types samples=S60,calldata/GT=int8,calldata/GP=float32] [--numbers calldata/GP=3]
                [--alt-number N] [--buffer-size N] [--chunk-length N] [--chunk-width N] [--compression gzip|none]
                [--python /path/to/python] [--runtime-version 1.2.1] [--timeout-seconds N]
            Write genotypes.h5 with the genuine scikit-allel 1.2.1 converter. Its default fields omit GP.
            The sample list has one name per line without a header. Output follows VCF sample order.
            Region includes both endpoints and selects records by POS. A tabix index accelerates region access.
            Dataset shapes, dtypes, chunking, and original software versions are recorded in runtime.json.
            An empty region completes with a warning and no genotype file. Errors and skips are in WARNINGS.md.
            Use tools/literature/scikit_allel_original_install.py to prepare the private Python environment.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("-h", "--help", "help").contains(args[0])) {
            out.print(HELP);
            ScikitAllelSlice.run(new String[]{"slice", "--help"}, out, err);
            ScikitAllelConvert.run(new String[]{"convert", "--help"}, out, err);
            return 0;
        }
        if (args[0].equals("convert")) return ScikitAllelConvert.run(args, out, err);
        if (args[0].equals("slice")) return ScikitAllelSlice.run(args, out, err);
        if (!args[0].equals("convert-original")) {
            err.println("FAIL2. Unknown scikit-allel command. See scikit-allel --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("scikit-allel", args[0], options, out, err,
                    (work, manifest, warnings) -> original(options, work, manifest, warnings));
        } catch (IllegalArgumentException failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See scikit-allel convert-original --help.");
            return 2;
        }
    }

    private static void original(Map<String, String> options, Path work, Map<String, Object> manifest,
                                 List<String> warnings) throws Exception {
        if (!VERSION.equals(options.getOrDefault("runtime-version", VERSION))) {
            throw new IOException("Use the verified --runtime-version " + VERSION);
        }
        int seconds = FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        for (var name : List.of("chunk-width", "chunk-length", "buffer-size", "alt-number")) {
            if (options.containsKey(name)) FollowupSupport.integer(options, name, 1, 1, Integer.MAX_VALUE);
        }
        Path worker = work.getParent().resolve("convert-worker.py");
        Path log = work.getParent().resolve("upstream.log");
        String python = FollowupSupport.executable(options.getOrDefault("python",
                System.getProperty("os.name").startsWith("Windows") ? "python" : "python3"));
        var command = new ArrayList<>(List.of(python, "-I", "-B", worker.toAbsolutePath().toString(),
                "--out", work.toAbsolutePath().toString()));
        for (var option : List.of("vcf", "samples")) {
            if (option.equals("samples") && !options.containsKey(option)) continue;
            Path path = Path.of(FollowupSupport.required(options, option)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(path) || !Files.isReadable(path)) {
                throw new VariantScoreAnalysis.Unavailable("Restore the readable --" + option + " at " + path);
            }
            manifest.put(option + "_sha256", FollowupSupport.hash(path));
            command.add("--" + option);
            command.add(path.toString());
        }
        for (var option : List.of("fields", "region", "group", "chunk-length", "chunk-width", "buffer-size", "compression", "alt-number", "numbers", "types")) {
            if (options.containsKey(option)) {
                command.add("--" + option);
                command.add(FollowupSupport.required(options, option));
            }
        }
        try (var stream = ScikitAllelCli.class.getResourceAsStream(WORKER)) {
            if (stream == null) throw new IOException("Rebuild the JAR with the scikit-allel conversion worker");
            Files.copy(stream, worker);
        }
        try {
            manifest.put("scikit_allel_required", VERSION);
            manifest.put("python", python);
            manifest.put("worker_sha256", FollowupSupport.hash(worker));
            Process process;
            try {
                process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(log.toFile()).start();
            } catch (IOException failure) {
                throw new VariantScoreAnalysis.Unavailable("Cannot launch --python. Supply the interpreter containing scikit-allel " + VERSION);
            }
            try {
                if (!process.waitFor(seconds, TimeUnit.SECONDS)) throw new IOException("Conversion timed out. Check the VCF, region index and --timeout-seconds");
            } finally {
                if (process.isAlive()) {
                    process.descendants().forEach(ProcessHandle::destroyForcibly);
                    process.destroyForcibly();
                    process.waitFor();
                }
            }
            String detail = "";
            int upstreamWarnings = 0;
            try (var lines = Files.newBufferedReader(log)) {
                for (String line; (line = lines.readLine()) != null;) {
                    if (!line.isBlank()) detail = line.strip();
                    if (line.startsWith("WARNING. ")) {
                        upstreamWarnings++;
                        if (upstreamWarnings <= 20) warnings.add(line.substring(9));
                    }
                }
            }
            if (upstreamWarnings > 20) warnings.add((upstreamWarnings - 20) + " additional upstream warnings are recorded in upstream.log");
            if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail);
            if (process.exitValue() != 0) throw new IOException("Original scikit-allel exited " + process.exitValue() + ". " + detail);
            if (!Files.isRegularFile(work.resolve("runtime.json"))) throw new IOException("Missing original conversion receipt. Inspect upstream.log");
        } finally {
            Files.deleteIfExists(worker);
        }
    }
}
