/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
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
import java.util.regex.Pattern;

/** Run the unmodified Han Lab 2.0.1 distribution with local, already aligned GWAS effects. */
final class MetasoftOriginal {
    static final String JAR_SHA = "76a28f59163513a42fa615460f6f593f42fc74b576d400f845136036f4ff7f17";
    static final String TABLE_SHA = "eba8c8f05bdccd63b5b5c118e373b8c5b4db2d2cfa549b8d7eeca01b6db1919c";
    private static final String SETUP = "Restore the personal-use Han Lab 2.0.1 files. See docs/literature/metasoft/ORIGINAL.md";
    private static final Pattern WHITESPACE = Pattern.compile("\\s+");
    private static final String HEADER_START = "RSID\t#STUDY\tPVALUE_FE\tBETA_FE\tSTD_FE\tPVALUE_RE\tBETA_RE\tSTD_RE\tPVALUE_RE2\tSTAT1_RE2\tSTAT2_RE2\tPVALUE_BE\tI_SQUARE\tQ\tPVALUE_Q\tTAU_SQUARE\t";
    static final String HELP = """
            metasoft analyze-original --input ALIGNED.txt --jar PRIVATE/Metasoft.jar --out NEW
                [--pvalue-table PRIVATE/HanEskinPvalueTable.txt] [--java PATH]
                [--heap-mb N] [--timeout-seconds N]
            Give one SNP per row: ID followed by beta and SE for each of two or more independent studies.
            Align effect alleles before analysis. NA or N/A in either field excludes that study at the SNP.
            The unmodified 2.0.1 program writes metasoft.out and metasoft.log using its default FE, RE and RE2 models.
            The local reference table defaults to HanEskinPvalueTable.txt next to the supplied JAR.
            """;

    private MetasoftOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        if (!args[0].equals("analyze-original")) {
            err.println("FAIL2. Use metasoft analyze-original --help.");
            return 2;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "jar", "pvalue-table", "java", "heap-mb", "timeout-seconds"));
            return VariantScoreAnalysis.execute("METASOFT", args[0], options, out, err,
                    (work, manifest, warnings) -> analyze(options, work, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See metasoft analyze-original --help.");
            return 2;
        }
    }

    private static Path readable(String value, String action) throws IOException {
        if (value == null || value.isBlank()) throw new VariantScoreAnalysis.Unavailable(action);
        Path p = Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new VariantScoreAnalysis.Unavailable(action + " at " + p);
        return p;
    }

    private static void requireDigest(Path path, String expected) throws IOException {
        if (!FollowupSupport.hash(path).equalsIgnoreCase(expected))
            throw new VariantScoreAnalysis.Unavailable(SETUP + ". Incorrect 2.0.1 SHA-256 at " + path);
    }

    private static void analyze(Map<String,String> options, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Path input = readable(FollowupSupport.required(options, "input"), "Restore the aligned --input file");
        Path jar = readable(options.get("jar"), SETUP + " and pass --jar");
        Path table = readable(options.getOrDefault("pvalue-table",
                jar.resolveSibling("HanEskinPvalueTable.txt").toString()), SETUP + " and pass --pvalue-table");
        requireDigest(jar, JAR_SHA);
        requireDigest(table, TABLE_SHA);
        var summary = inspect(input);
        long rows = summary.rows(), studies = summary.studies(), eligible = summary.eligible();
        String inputHash = FollowupSupport.hash(input);
        manifest.put("input_sha256", inputHash);
        manifest.put("runtime_distribution", "METASOFT 2.0.1");
        manifest.put("upstream_jar_sha256", JAR_SHA);
        manifest.put("pvalue_table_sha256", TABLE_SHA);
        manifest.put("input_variant_rows", rows);
        manifest.put("study_columns", studies);
        manifest.put("rows_with_two_or_more_studies", eligible);
        manifest.put("missing_study_pairs", summary.missingPairs());
        String java = FollowupSupport.executable(options.getOrDefault("java",
                Path.of(System.getProperty("java.home"), "bin",
                        System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java").toString()));
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        var command = new ArrayList<>(List.of(java, "-Duser.language=en", "-Duser.country=US", "-Dfile.encoding=UTF-8"));
        if (options.containsKey("heap-mb"))
            command.add("-Xmx" + FollowupSupport.integer(options, "heap-mb", 1024, 32, Integer.MAX_VALUE) + "m");
        command.addAll(List.of("-jar", jar.toString(), "-input", input.toString(), "-output", "metasoft.out",
                "-log", "metasoft.log", "-pvalue_table", table.toString()));
        Path console = work.getParent().resolve("upstream.log");
        Process process;
        try {
            process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(console.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Could not run Java. Supply a working JVM with --java");
        }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("METASOFT timed out. Check the input size or increase --timeout-seconds");
        } finally {
            if (process.isAlive()) { process.destroyForcibly(); process.waitFor(); }
        }
        if (process.exitValue() != 0)
            throw new IOException("METASOFT exited " + process.exitValue() + ". Check upstream.log and the JVM heap");
        Path results = work.resolve("metasoft.out");
        Path log = work.resolve("metasoft.log");
        if (!Files.isRegularFile(results) || !Files.isRegularFile(log))
            throw new IOException("Original output is incomplete. Read upstream.log and verify input and Java settings");
        if (Files.readAllLines(log).stream().noneMatch(s -> s.strip().equals("Number of SNPs analyzed: " + eligible)))
            throw new IOException("The original run log did not confirm the expected number of analyzable rows");
        validateResults(results, input, rows, warnings);
        if (!FollowupSupport.hash(input).equals(inputHash)) throw new IOException("Input changed while METASOFT ran");
        if (rows == 0) warnings.add("The input contains zero variant rows. Supply aligned beta/SE pairs for each SNP.");
        else if (eligible < rows) warnings.add((rows-eligible) + " of " + rows
                + " rows have fewer than two observed study effects. Their meta-analysis and heterogeneity values are NA.");
        if (summary.partialPairs() > 0) warnings.add(summary.partialPairs()
                + " partially missing beta/SE pairs were omitted by METASOFT. Check both columns if those studies should contribute.");
        manifest.put("java", java);
        manifest.put("metasoft_output_sha256", FollowupSupport.hash(results));
        manifest.put("metasoft_log_sha256", FollowupSupport.hash(log));
    }

    // Noncomment variants have a single identifier and equally many beta/SE pairs throughout the file.
    private static String nextVariant(BufferedReader reader) throws IOException {
        for (String line; (line = reader.readLine()) != null;) {
            if (line.isBlank() || line.startsWith("#")) continue;
            if (Character.isWhitespace(line.charAt(0)))
                throw new IOException("Remove leading whitespace before the first variant ID or comment marker");
            return line;
        }
        return null;
    }

    private static boolean missing(String s) { return s.equals("NA") || s.equals("N/A"); }

    private record InputSummary(long rows, long studies, long eligible, long missingPairs, long partialPairs) {}

    private static InputSummary inspect(Path input) throws IOException {
        long rows = 0, studies = 0, eligible = 0, missing = 0, partial = 0;
        try (var reader = Files.newBufferedReader(input)) {
            for (String row; (row = nextVariant(reader)) != null;) {
                rows++;
                String[] fields = WHITESPACE.split(row);
                long n = (fields.length-1)/2;
                if (fields.length < 5 || fields.length % 2 == 0 || rows > 1 && n != studies)
                    throw new IOException("Variant row " + rows + " requires an ID followed by beta/SE pairs for the same two or more studies");
                studies = n;
                int count = 0;
                for (int i = 1; i < fields.length; i += 2) {
                    boolean noBeta = missing(fields[i]), noSe = missing(fields[i+1]);
                    if (noBeta || noSe) { missing++; if (noBeta != noSe) partial++; continue; }
                    try {
                        double beta = Double.parseDouble(fields[i]), se = Double.parseDouble(fields[i+1]);
                        if (!Double.isFinite(beta) || !Double.isFinite(se) || se <= 0)
                            throw new NumberFormatException();
                    } catch (NumberFormatException e) {
                        throw new IOException("Variant row " + rows + " has invalid beta or SE in study " + ((i+1)/2)
                                + ". Use finite effects, positive finite SEs or NA/N/A.");
                    }
                    count++;
                }
                if (count >= 2) eligible++;
            }
        }
        return new InputSummary(rows, studies, eligible, missing, partial);
    }

    private static boolean undefinedNumber(String value) {
        return value.equalsIgnoreCase("NAN") || value.equalsIgnoreCase("INFINITY")
                || value.equalsIgnoreCase("-INFINITY") || value.equalsIgnoreCase("+INFINITY");
    }

    private static void validateResults(Path output, Path input, long expected, List<String> warnings) throws IOException {
        long n = 0, nonfinite = 0, zeroP = 0;
        try (var table = Files.newBufferedReader(output); var source = Files.newBufferedReader(input)) {
            String header = table.readLine();
            if (header == null || !header.startsWith(HEADER_START)) throw new IOException("Unrecognized original METASOFT output header");
            for (String row; (row = table.readLine()) != null;) {
                n++;
                String[] fields = row.split("\t");
                String original = nextVariant(source);
                String[] inputFields = original == null ? new String[0] : WHITESPACE.split(original);
                if (inputFields.length < 5 || fields.length != 15 + inputFields.length || !fields[0].equals(inputFields[0]))
                    throw new IOException("Original result row " + n + " is truncated or out of order");
                int valid = 0;
                for (int i = 1; i < inputFields.length; i += 2)
                    if (!missing(inputFields[i]) && !missing(inputFields[i+1])) valid++;
                if (!fields[1].equals(Integer.toString(valid)))
                    throw new IOException("Original result row " + n + " has the wrong number of contributing studies");
                if (valid >= 2) {
                    if (Arrays.stream(fields, 2, fields.length).anyMatch(MetasoftOriginal::undefinedNumber))
                        nonfinite++;
                    if (fields[14].equals("0.00000")) zeroP++;
                }
            }
            if (n != expected || nextVariant(source) != null) throw new IOException("Original METASOFT row count differs from input");
        }
        if (nonfinite > 0) warnings.add(nonfinite + " original rows have nonfinite model output. Check the effect/SE scale and inspect metasoft.out.");
        if (zeroP > 0) warnings.add(zeroP + " original Q P values reached zero at numerical precision. Treat them as unresolved extreme tails.");
    }
}
