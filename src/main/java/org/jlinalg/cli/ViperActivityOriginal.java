/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs documented functions from a user-provided Bioconductor viper installation. */
final class ViperActivityOriginal {
    private ViperActivityOriginal() {}
    private static final String SETUP = "Use an authorized installation of the requested release. Install historical GPL viper 1.6.1 with tools/literature/viper-activity/install_original.py; for metaVIPER supply your own licensed R installation. See docs/literature/viper-activity/ORIGINAL.md";
    private static final String RESOURCE = "/org/jlinalg/cli/viper-activity-original.R";
    private static final Set<String> METHODS = Set.of("none", "scale", "mad", "rank", "ttest");
    private static final Set<String> OPERATIONS = Set.of("area-original", "viper-original", "meta-original", "ttest-original");
    private static final String HELP = """
            viper-activity area-original|viper-original|meta-original --expression FILE --regulon FILE --out NEW
            viper-activity ttest-original --expression FILE --groups FILE --group1 LABEL --group2 LABEL --out NEW
              [--rscript Rscript] [--library DIR] [--release VERSION] [--timeout-seconds 3600]
              area/viper/meta: --minsize N. viper/meta: --method none|scale|rank|mad|ttest
              --eset-filter true|false --adaptive-size true|false. meta: --mvws NUMBER[,NUMBER]
            Supply the licensed R package in your own environment. One gene per expression row,
            one sample per column. Regulon TSV fields: network, regulator, target, tfmode, likelihood.
            Outputs activity.tsv (normalized scores), enrichment.tsv (area only), or signature.tsv (two-group test).
            """;

    static int run(String operation, String[] args, PrintStream out, PrintStream err) {
        if (!OPERATIONS.contains(operation)) { err.println("Unknown viper-activity original operation."); return 2; }
        if (args.length == 0 || (args.length == 1 && Set.of("-h", "--help", "help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            Set<String> allowed = new HashSet<>(Set.of("expression", "rscript", "library", "release", "timeout-seconds", "out"));
            if (operation.equals("ttest-original")) allowed.addAll(Set.of("groups", "group1", "group2"));
            else {
                allowed.addAll(Set.of("regulon", "minsize"));
                if (!operation.equals("area-original")) allowed.addAll(Set.of("method", "eset-filter", "adaptive-size"));
                if (operation.equals("meta-original")) allowed.add("mvws");
            }
            var options = FollowupSupport.options(args, allowed);
            return VariantScoreAnalysis.execute("viper-activity", operation, options, out, err,
                    (dir, manifest, warnings) -> execute(operation, options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See viper-activity " + operation + " --help.");
            return 2;
        }
    }

    private static Path input(Map<String,String> options, String key) throws Exception {
        Path path = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " table " + path);
        return path;
    }

    private static void execute(String op, Map<String,String> options, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        boolean test = op.equals("ttest-original");
        Path expression = input(options, "expression");
        String edgeKey = test ? "groups" : "regulon";
        Path edges = input(options, edgeKey);
        String release = options.getOrDefault("release", op.equals("meta-original") ? "1.46.0" : "1.6.1");
        if (!release.matches("[0-9]+(?:[.][0-9]+){2,3}")) throw new IOException("Supply an exact --release such as 1.46.0");
        int minsize = FollowupSupport.integer(options, "minsize", op.equals("area-original") ? 20 : 25, 1, Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 3600, 1, 604800);
        String method = options.getOrDefault("method", "none");
        if (!METHODS.contains(method)) throw new IOException("Unknown --method " + method);
        boolean filter = FollowupSupport.bool(options, "eset-filter", true);
        boolean adaptive = FollowupSupport.bool(options, "adaptive-size", false);
        String mvws = options.getOrDefault("mvws", "1");
        String[] weights = mvws.split(",", -1);
        if (weights.length > 2) throw new IOException("--mvws expects one exponent or two sigmoid parameters");
        for (String value : weights) {
            if (!Double.isFinite(Double.parseDouble(value))) throw new IOException("Supply finite --mvws values");
        }
        String group1 = test ? FollowupSupport.required(options, "group1") : "";
        String group2 = test ? FollowupSupport.required(options, "group2") : "";
        if (test && group1.equals(group2)) throw new IOException("Choose two distinct group labels");
        String expressionHash = FollowupSupport.hash(expression);
        String edgeHash = FollowupSupport.hash(edges);
        manifest.put("expression_sha256", expressionHash);
        manifest.put(edgeKey + "_sha256", edgeHash);
        manifest.put("requested_viper_version", release);
        Path driver = dir.resolve("viper-activity-original.R");
        try (var in = ViperActivityOriginal.class.getResourceAsStream(RESOURCE)) {
            if (in == null) throw new IOException("Packaged original driver unavailable. Rebuild the executable");
            Files.copy(in, driver);
        }
        String program = options.getOrDefault("rscript", "Rscript");
        if (program.contains("/") || program.contains("\\")) program = Path.of(program).toAbsolutePath().normalize().toString();
        Path log = dir.resolve("original.log");
        var builder = new ProcessBuilder(program, "--vanilla", driver.toAbsolutePath().toString(), op,
                expression.toString(), edges.toString(), release, Integer.toString(minsize), method,
                Boolean.toString(filter), Boolean.toString(adaptive), mvws, group1, group2, dir.toAbsolutePath().toString())
                .directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        if (options.containsKey("library")) {
            Path library = Path.of(FollowupSupport.required(options, "library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(library)) throw new VariantScoreAnalysis.Unavailable("Missing R library " + library + ". " + SETUP);
            builder.environment().put("R_LIBS_USER", library.toString());
        }
        Process process;
        try { process = builder.start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not launch Rscript. " + SETUP); }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("R exceeded --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue() != 0) {
            String detail = Files.readString(log).strip();
            if (detail.length() > 1400) detail = detail.substring(detail.length() - 1400);
            if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + SETUP);
            throw new IOException("Upstream R analysis failed. " + detail);
        }
        if (!expressionHash.equals(FollowupSupport.hash(expression)) || !edgeHash.equals(FollowupSupport.hash(edges)))
            throw new IOException("Input tables changed during execution");
        var outputs = new ArrayList<>(List.of("runtime.tsv", test ? "signature.tsv" : "activity.tsv"));
        if (op.equals("area-original")) outputs.add("enrichment.tsv");
        for (String name : outputs) {
            Path file = dir.resolve(name);
            if (!Files.isRegularFile(file) || Files.size(file) == 0) throw new IOException("Original R driver omitted " + name);
        }
        Path notices = dir.resolve("upstream-warnings.txt");
        warnings.addAll(Files.readAllLines(notices));
        Files.delete(notices);
        Files.delete(driver);
    }
}
