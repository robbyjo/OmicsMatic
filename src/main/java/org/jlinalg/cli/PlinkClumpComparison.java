/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

/** Explicitly requested comparison with a local genetics PLINK 1.9 binary. */
final class PlinkClumpComparison {
    private PlinkClumpComparison() {}
    private static final String[] HEADER = "CHR F SNP BP P TOTAL NSIG S05 S01 S001 S0001 SP2".split(" ");

    static void run(Path dir, Map<String,String> opts, Map<String,Pin> pins, List<Path> reports,
                    PlinkClumpCli.Options options, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        Path exe = pins.get("compare-plink").path().toAbsolutePath().normalize();
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 3600, 1, 86400);
        Path scratch = Files.createDirectory(dir.resolve("comparison"));
        Path log = scratch.resolve("console.txt");
        try {
            int code = AnalysisFileSupport.process(List.of(exe.toString(), "--version"), log, scratch, 30);
            String version;
            try (var reader = Files.newBufferedReader(log)) {
                version = reader.readLine();
            }
            if (code != 0 || version == null || !version.startsWith("PLINK v1.9"))
                throw new VariantScoreAnalysis.Unavailable("Supply the genetics PLINK 1.9 executable, distinct from PuTTY plink");
            manifest.put("comparison_version", version.strip());
            var cmd = new ArrayList<>(List.of(exe.toString(), "--bfile",
                    Path.of(opts.get("bfile")).toAbsolutePath().normalize().toString(), "--clump"));
            for (Path report : reports) cmd.add(report.toAbsolutePath().normalize().toString());
            cmd.addAll(List.of("--clump-snp-field", options.snpField(), "--clump-field", options.pField(),
                    "--threads", "1", "--out", "original"));
            for (String key : List.of("p1", "p2", "r2", "kb")) {
                if (opts.containsKey(key)) cmd.addAll(List.of("--clump-" + key, opts.get(key)));
            }
            if (options.overlap()) cmd.add("--clump-allow-overlap");
            if (options.indexFirst()) cmd.add("--clump-index-first");
            for (String key : List.of("keep", "extract")) {
                if (pins.containsKey(key))
                    cmd.addAll(List.of("--" + key, pins.get(key).path().toAbsolutePath().normalize().toString()));
            }
            if (AnalysisFileSupport.process(cmd, log, scratch, timeout) != 0)
                throw new IOException("Original PLINK failed. Check filtered sample counts, file headers and support for these options in "
                        + version + ". Run without --compare-plink for the Java analysis alone");
            Path original = scratch.resolve("original.clumped");
            Path calculated = dir.resolve("clumped.tsv");
            if (!Files.exists(original) && !Files.exists(calculated)) {
                manifest.put("comparison_status", "NO_REPORT");
                return;
            }
            if (Files.exists(original)) Files.copy(original, dir.resolve("upstream.clumped"));
            int count = differences(original, calculated, dir);
            manifest.put("comparison_status", count == 0 ? "MATCH" : "DIFFERENCES");
            manifest.put("difference_count", count);
            if (count > 0) warnings.add("WARNING. " + count + " report differences with " + version
                    + ". Review differences.tsv and original index ties before interpreting leads. No results were replaced.");
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    private static int differences(Path ref, Path java, Path dir) throws IOException {
        try (var source = open(ref); var result = open(java);
             var diff = VariantScoreAnalysis.output(dir, "differences.tsv", "ROW", "FIELD", "PLINK", "JAVA")) {
            int count = 0;
            for (long row = 1; ; row++) {
                String[] a = next(source), b = next(result);
                if (a == null && b == null) return count;
                if (a == null || b == null) {
                    diff.printRecord(row, "ROW", a == null ? "NA" : a[2], b == null ? "NA" : b[2]);
                    count++;
                    continue;
                }
                for (int i = 0; i < HEADER.length; i++) {
                    if (i == 4 ? sameP(a[i], b[i]) : a[i].equals(b[i])) continue;
                    diff.printRecord(row, HEADER[i], a[i], b[i]);
                    count++;
                }
            }
        }
    }

    // PLINK prints three significant digits. Java keeps the input double in the report.
    private static boolean sameP(String text, String raw) throws IOException {
        double p = PlinkClumpTable.parseProbability(raw, "Java report");
        double reported = PlinkClumpTable.parseProbability(text, "PLINK report");
        double tolerance = p == 0 ? 0 : 0.500001 * Math.pow(10, Math.floor(Math.log10(p)) - 2);
        return Math.abs(p - reported) <= tolerance;
    }

    private static BufferedReader open(Path path) throws IOException {
        if (!Files.exists(path)) return null;
        var reader = Files.newBufferedReader(path);
        try {
            if (!Arrays.equals(next(reader), HEADER)) throw new IOException("Unexpected PLINK report header in " + path);
            return reader;
        } catch (IOException ex) {
            reader.close();
            throw ex;
        }
    }

    private static String[] next(BufferedReader reader) throws IOException {
        if (reader == null) return null;
        String line;
        while ((line = reader.readLine()) != null) {
            if (line.isBlank()) continue;
            String[] parts = line.strip().split("\\s+");
            if (parts.length != HEADER.length) throw new IOException("Unexpected PLINK report columns");
            return parts;
        }
        return null;
    }
}
