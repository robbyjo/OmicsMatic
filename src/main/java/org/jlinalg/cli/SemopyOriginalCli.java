/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

final class SemopyOriginalCli {
    static final String HELP = """
            semopy fit-original --data OBSERVATIONS.tsv[.gz] --model MODEL.txt --out NEW
              [--objective MLW|FIML|ULS|GLS|WLS|DWLS] [--solver SLSQP|L-BFGS-B]
              [--information expected|observed|none] [--standardized false] [--robust-se false]
              [--missing source|listwise|error] [--max-iterations 10000] [--timeout-seconds 3600]
              [--python PYTHON]
            Run semopy.Model 2.3.11 with regressions (~), factor loadings (=~) and covariances (~~).
            Input TSV has one observation per row and a header for each column. Extra columns are ignored.
            Defaults use MLW, SLSQP, expected information and semopy's handling of missing values.
            estimates.tsv contains the original parameter table; fit.tsv contains optimizer diagnostics.
            Install semopy==2.3.11 and its dependencies in the selected Python, or set OMICSMATIC_SEMOPY_PYTHON.
            """;
    private static final Set<String> OPTIONS = Set.of("model", "data", "out", "objective", "solver", "information",
            "standardized", "robust-se", "missing", "max-iterations", "timeout-seconds", "python");
    private SemopyOriginalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("semopy", "fit-original", options, out, err,
                    (work, manifest, warnings) -> fit(options, work, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage());
            return 2;
        }
    }

    static List<String> settings(Map<String,String> options) {
        var args = new ArrayList<String>();
        choice(args, options, "objective", "MLW", Set.of("MLW", "FIML", "ULS", "GLS", "WLS", "DWLS"));
        choice(args, options, "solver", "SLSQP", Set.of("SLSQP", "L-BFGS-B"));
        choice(args, options, "information", "expected", Set.of("expected", "observed", "none"));
        choice(args, options, "missing", "source", Set.of("source", "listwise", "error"));
        if (FollowupSupport.bool(options, "standardized", false)) args.add("--standardized");
        if (FollowupSupport.bool(options, "robust-se", false)) {
            if ("none".equals(options.get("information")))
                throw new IllegalArgumentException("--robust-se true requires expected or observed information");
            args.add("--robust-se");
        }
        int iterations = FollowupSupport.integer(options, "max-iterations", 10000, 1, Integer.MAX_VALUE);
        args.addAll(List.of("--max-iterations", Integer.toString(iterations)));
        return args;
    }

    private static void choice(List<String> args, Map<String,String> options, String key, String fallback, Set<String> allowed) {
        String value = options.getOrDefault(key, fallback);
        if (!allowed.contains(value)) throw new IllegalArgumentException("--" + key + " accepts " + String.join(", ", new java.util.TreeSet<>(allowed)));
        args.addAll(List.of("--" + key, value));
    }

    private static Path input(Map<String,String> options, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Restore --" + key + " file " + path);
        return path;
    }

    private static String interpreter(Map<String,String> options) {
        Path linux = Path.of(System.getProperty("user.home"), ".local", "share", "omicsmatic", "semopy", "2.3.11", "venv", "bin", "python");
        String fallback = System.getProperty("os.name").toLowerCase(Locale.ROOT).contains("windows") ? "python" : "python3";
        if (Files.isExecutable(linux)) fallback = linux.toString();
        return FollowupSupport.executable(options.getOrDefault("python", System.getenv().getOrDefault("OMICSMATIC_SEMOPY_PYTHON", fallback)));
    }

    private static void fit(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var settings = settings(options);
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        Path model = input(options, "model"), data = input(options, "data");
        String modelHash = FollowupSupport.hash(model), dataHash = FollowupSupport.hash(data);
        Path worker = work.resolve("semopy-fit.py");
        try (InputStream source = SemopyOriginalCli.class.getResourceAsStream("/org/jlinalg/semopy/fit.py")) {
            if (source == null) throw new IOException("The packaged semopy/fit.py is missing; rebuild the CLI");
            Files.copy(source, worker);
        }
        var args = new ArrayList<>(List.of(interpreter(options), "-B", worker.toString(), "--model", model.toString(),
                "--data", data.toString(), "--out", work.toString()));
        args.addAll(settings);
        manifest.put("semopy_version_required", "2.3.11");
        manifest.put("python", args.get(0));
        manifest.put("model_sha256", modelHash);
        manifest.put("data_sha256", dataHash);
        manifest.put("settings", settings);
        Path root = work.getParent();
        Path log = root.resolve("original.log");
        int status = launch(args, work, log, timeout);
        manifest.put("original_worker_exit", status);
        if (!modelHash.equals(FollowupSupport.hash(model)) || !dataHash.equals(FollowupSupport.hash(data)))
            throw new IOException("Model or observation data changed during the original fit");
        Path notes = work.resolve("provider-warnings.txt");
        if (Files.isRegularFile(notes)) {
            var observed = Files.readAllLines(notes);
            if (!observed.isEmpty()) {
                Files.move(notes, root.resolve("provider-warnings.txt"));
                warnings.add("Original semopy reported " + observed.size() + " diagnostic(s); inspect provider-warnings.txt. " + observed.get(0));
            } else Files.delete(notes);
        }
        if (status != 0) {
            if (Files.isRegularFile(work.resolve("fit.tsv"))) Files.move(work.resolve("fit.tsv"), root.resolve("optimizer-attempt.tsv"));
            String detail;
            try (var lines = Files.lines(log)) { detail = lines.filter(s -> !s.isBlank()).reduce((first,last) -> last).orElse("See original.log"); }
            if (status == 3) throw new VariantScoreAnalysis.Unavailable(detail);
            throw new IOException("semopy fit failed (worker exit " + status + "). " + detail + ". Inspect original.log");
        }
        for (String product : List.of("estimates.tsv", "fit.tsv", "runtime.json")) {
            Path path = work.resolve(product);
            if (!Files.isRegularFile(path) || Files.size(path) == 0)
                throw new IOException("Original semopy fit did not produce its required " + product);
        }
        Files.delete(worker);
    }

    private static int launch(List<String> args, Path work, Path log, int timeout) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Cannot launch semopy's Python interpreter. Set --python or OMICSMATIC_SEMOPY_PYTHON. " + e.getMessage());
        }
        try {
            if (!process.waitFor(timeout, java.util.concurrent.TimeUnit.SECONDS))
                throw new IOException("Original semopy exceeded --timeout-seconds; inspect original.log and adjust the limit");
            return process.exitValue();
        } finally {
            if (process.isAlive()) { process.destroyForcibly(); process.waitFor(); }
        }
    }
}
