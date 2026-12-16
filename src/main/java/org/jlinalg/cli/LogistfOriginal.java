/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class LogistfOriginal {
    private static final String VERSION = "1.26.1";
    private static final Set<String> OPTIONS = Set.of("input", "out", "response", "offset", "predictors",
            "test", "null", "confidence", "rscript", "expected-version", "timeout");
    static final String HELP = """
            logistf fit-original --input design.tsv[.gz] --out NEW [--response outcome] [--predictors x1,x2]
              [--offset COLUMN] [--test TERM] [--null 0] [--confidence 0.95]
              [--rscript Rscript] [--expected-version 1.26.1] [--timeout SECONDS]
              Fits original R logistf 1.26.1 to an explicit numeric design with an intercept.
              Reports stock covariance, a fixed-coefficient test and an optional selected-term profile interval.
              test.tsv preserves the original P and gives the stable log upper tail for the same likelihood ratio.
            """;

    private LogistfOriginal() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("logistf", "fit-original", opts, out, err,
                    (dir, manifest, warnings) -> fit(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See logistf fit-original --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                            List<String> warnings) throws Exception {
        String expected = opts.getOrDefault("expected-version", VERSION);
        if (!expected.matches("[0-9]+(\\.[0-9]+)+")) throw new IOException("--expected-version requires a numerical package version");
        if (!VERSION.equals(expected)) throw new VariantScoreAnalysis.Unavailable(
                "This original operation requires logistf " + VERSION + "; you requested " + expected);
        int timeout = FollowupSupport.integer(opts, "timeout", 3600, 1, Integer.MAX_VALUE);
        double confidence = LogistfCli.confidence(opts);
        Path input = Path.of(FollowupSupport.required(opts,"input"));
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Supply the existing input design TSV");
        String inputHash = FollowupSupport.hash(input);
        var data = LogistfCli.read(opts);
        Path root = dir.toAbsolutePath();
        Path transport = Files.createDirectory(root.resolve("transport"));
        try {
            Path numeric = transport.resolve("numeric.tsv");
            try (var writer = Files.newBufferedWriter(numeric)) {
                writer.write(".y\t.offset");
                for (int j = 1; j < data.terms().size(); j++) writer.write("\tx" + j);
                writer.newLine();
                for (int i = 0; i < data.y().length; i++) {
                    writer.write(Double.toString(data.y()[i]));
                    writer.write("\t" + data.offset()[i]);
                    for (int j = 1; j < data.terms().size(); j++) writer.write("\t" + data.x()[i][j]);
                    writer.newLine();
                }
            }
            Path labels = transport.resolve("terms.txt");
            Files.write(labels, data.terms(), StandardCharsets.UTF_8);
            Path script = transport.resolve("worker.R");
            try (var stream = LogistfOriginal.class.getResourceAsStream("/org/jlinalg/cli/logistf-original.R")) {
                if (stream == null) throw new IOException("Rebuild the JAR with the bundled logistf-original.R worker");
                Files.copy(stream, script);
            }
            manifest.put("worker_sha256", FollowupSupport.hash(script));
            Path log = root.resolve("original.log");
            var pb = new ProcessBuilder(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),
                    "--vanilla", script.toString(), numeric.toString(), labels.toString(), root.toString(),
                    Integer.toString(data.tested() + 1), Double.toString(data.nullValue()),
                    opts.containsKey("confidence") ? Double.toString(confidence) : "none");
            pb.directory(transport.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            Process child;
            try {
                child = pb.start();
            } catch (IOException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. Set --rscript to an executable with logistf " + VERSION);
            }
            try {
                if (!child.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Original logistf exceeded --timeout " + timeout);
            } finally {
                if (child.isAlive()) {
                    OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly().waitFor();
                }
            }
            if (child.exitValue() != 0) {
                String detail = Files.readString(log).strip();
                if (child.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original logistf exited " + child.exitValue() + ". " + detail);
            }
            int n = data.terms().size();
            requireTable(root, "coefficients.tsv", "term\testimate\tstd_error", n);
            requireTable(root, "covariance.tsv", "term1\tterm2\tcovariance", (long) n * n);
            requireTable(root, "test.tsv", "term\tnull_value\tpenalized_loglik_full\tpenalized_loglik_constrained\tlikelihood_ratio\tp_value\tlog_p_value", 1);
            if (opts.containsKey("confidence")) requireTable(root, "profile.tsv", "term\tconfidence\tlower\tupper", 1);
            requireTable(root, "runtime.tsv", "key\tvalue", 12);
            if (!inputHash.equals(FollowupSupport.hash(input))) throw new IOException("The input design changed during the original fit");
            Path notices = root.resolve("original-warnings.txt");
            if (Files.exists(notices)) warnings.addAll(Files.readAllLines(notices));
            manifest.put("input_sha256", inputHash);
            manifest.put("package_version", VERSION);
            manifest.put("observations", data.y().length);
            manifest.put("terms", data.terms());
            manifest.put("tested_term", data.terms().get(data.tested()));
            manifest.put("null_value", data.nullValue());
            if (opts.containsKey("confidence")) manifest.put("confidence", confidence);
        } finally {
            FollowupSupport.removeTree(transport);
        }
    }

    private static void requireTable(Path dir, String file, String header, long expected) throws IOException {
        try (var reader = Files.newBufferedReader(dir.resolve(file))) {
            if (!header.equals(reader.readLine())) throw new IOException("Invalid original table header in " + file);
            int columns = header.split("\t", -1).length;
            long count = 0;
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.split("\t", -1).length != columns) throw new IOException("Invalid fields in " + file);
                count++;
            }
            if (count != expected) throw new IOException("Expected " + expected + " original rows in " + file + ", found " + count);
        }
    }
}
