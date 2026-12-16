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

/** Dispatch association QQ plots and the upstream gaston R graphics implementation. */
final class GastonCli {
    private static final String RELEASE = "1.6";
    private static final String HELP = """
            gaston qq-original --input RESULTS.tsv[.gz] --out NEW [--p-column p] [--thinning true|false]
              [--confidence-level 0.95] [--rscript PATH] [--r-library DIR] [--timeout-seconds N]
            Runs CRAN gaston 1.6 qqplot.pvalues on a column of a headered TSV.
            Writes the original qq.pdf, displayed points.tsv, 200-row confidence band.tsv, counts.tsv and runtime.tsv.
            Missing and zero p-values are omitted. For repeated constant observations, use --thinning false.
            """;

    private GastonCli() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "-h", "--help").contains(args[0])) {
            out.print(HELP);
            return GastonNative.run(new String[]{"qq", "--help"}, out, err);
        }
        if (args[0].equals("qq")) return GastonNative.run(args, out, err);
        if (!args[0].equals("qq-original")) {
            err.println("FAIL2. Unknown operation. See gaston --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "rscript", "r-library", "timeout-seconds", "p-column", "thinning", "confidence-level"));
            return VariantScoreAnalysis.execute("gaston", args[0], options, out, err,
                    (work, manifest, warnings) -> estimate(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gaston qq-original --help.");
            return 2;
        }
    }

    private static void estimate(Map<String,String> options, Path work, Map<String,Object> manifest,
                                 List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(options, "input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !Files.isReadable(input))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable --input association table " + input);
        String library = "";
        if (options.containsKey("r-library")) {
            Path dir = Path.of(options.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(dir)) throw new VariantScoreAnalysis.Unavailable("Restore --r-library " + dir);
            library = dir.toString();
        }
        int seconds = FollowupSupport.integer(options, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        String column = options.getOrDefault("p-column", "p");
        if (column.isBlank() || column.indexOf('\t') >= 0 || column.indexOf('\n') >= 0)
            throw new IllegalArgumentException("Supply a literal nonempty --p-column name");
        String thinning = options.getOrDefault("thinning", "true");
        if (!Set.of("true", "false").contains(thinning)) throw new IllegalArgumentException("--thinning must be true or false");
        double level = Double.parseDouble(options.getOrDefault("confidence-level", "0.95"));
        if (!(level > 0 && level < 1)) throw new IllegalArgumentException("--confidence-level must be between zero and one");
        String rscript = FollowupSupport.executable(options.getOrDefault("rscript", "Rscript"));
        Path script = work.resolve("qq.R");
        try (var source = GastonCli.class.getResourceAsStream("/org/jlinalg/gaston/qq.R")) {
            if (source == null) throw new IOException("Rebuild the JAR with the gaston worker");
            Files.copy(source, script);
        }
        manifest.put("provider", "CRAN gaston " + RELEASE);
        manifest.put("function", "gaston::qqplot.pvalues");
        manifest.put("p_column", column);
        manifest.put("thinning", thinning);
        manifest.put("confidence_level", level);
        manifest.put("input_sha256", FollowupSupport.hash(input));
        manifest.put("worker_sha256", FollowupSupport.hash(script));
        Path log = work.getParent().resolve("upstream.log");
        Process child;
        try {
            child = new ProcessBuilder(rscript, "--vanilla", script.toAbsolutePath().toString(),
                    input.toString(), work.toAbsolutePath().toString(), library, column, thinning, Double.toString(level))
                    .directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. Supply --rscript PATH and a library containing gaston " + RELEASE);
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(seconds, TimeUnit.SECONDS)) throw new IOException("R timed out. Review upstream.log or set --timeout-seconds");
        } finally {
            if (child.isAlive()) {
                child.descendants().forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor();
            }
            Files.deleteIfExists(script);
        }
        String last = "";
        String diagnostic = "";
        try (var reader = Files.newBufferedReader(log)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (!line.isBlank()) last = line.strip();
                if (line.startsWith("WARNING. ")) warnings.add(line.substring(9));
                if (line.startsWith("SKIP3. ") || line.startsWith("FAIL2. ")) diagnostic = line.substring(7);
            }
        }
        if (!diagnostic.isEmpty()) last = diagnostic;
        if (child.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(last);
        if (child.exitValue() != 0) throw new IOException("gaston exited " + child.exitValue() + ". " + last + ". See upstream.log");
        for (String name : List.of("qq.pdf", "points.tsv", "band.tsv", "counts.tsv", "runtime.tsv")) {
            Path product = work.resolve(name);
            if (!Files.isRegularFile(product) || Files.size(product) == 0) throw new IOException("Missing gaston output " + name);
            manifest.put(name + "_sha256", FollowupSupport.hash(product));
        }
    }
}
