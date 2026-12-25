/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** One Benjamini-Hochberg family across all quantitative marker-trait pairs. */
final class PlinkGlobalBh {
    private PlinkGlobalBh() {}
    private static final int MAX = 8_000_000;

    static void scan(Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        long n = ((Number) manifest.get("reportable_tests")).longValue();
        if (n > MAX) throw new IOException("Global BH exceeds eight million tests. Rerun without --adjust "
                + "and adjust the full family externally");
        if (((Number) manifest.get("withheld_tests")).longValue() != 0
                || ((Number) manifest.get("withheld_traits")).intValue() != 0)
            warnings.add("WARNING. Global BH includes reportable tests only. Review excluded traits and variants "
                    + "against the intended testing family before interpreting adjusted values.");
        process(dir, dir.resolve("results.tsv"), n, true, manifest, warnings);
    }

    static void adjust(Map<String,String> o, String recipe, Path dir, Map<String,Object> manifest,
                       List<String> warnings) throws Exception {
        PlinkToolsCli.validateOptions(o, Set.of("task", "model", "engine", "associations", "total-tests", "out", "options-file"));
        if (!required(o, "engine").equals("native")) throw new IOException("Use --engine native");
        var files = new LinkedHashMap<String,Path>();
        files.put("associations", Path.of(required(o, "associations")));
        if (o.containsKey("options-file")) files.put("options-file", Path.of(required(o, "options-file")));
        var hashes = new LinkedHashMap<String,String>();
        for (var e : files.entrySet()) {
            Path p = e.getValue();
            if (!Files.exists(p)) throw new NoSuchFileException(p.toString());
            if (!Files.isRegularFile(p) || Files.size(p) > (e.getKey().equals("associations") ? 256L << 20 : 1L << 20))
                throw new IOException("Check type and size of " + e.getKey());
            hashes.put(e.getKey(), hash(p));
        }
        if (!Objects.equals(recipe, hashes.get("options-file"))) throw new IOException("Options file changed");
        manifest.put("input_sha256", hashes);
        long total = 0;
        if (o.containsKey("total-tests")) {
            total = Long.parseLong(required(o, "total-tests"));
            if (total <= 0 || total > (1L << 53)) throw new IOException("Use a positive exact integer count up to 2^53");
        }
        process(dir, files.get("associations"), total, false, manifest, warnings);
        PlinkGlmInputs.verify(files, hashes);
    }

    private record Pair(String trait, String id) {}

    private static void process(Path dir, Path file, long total, boolean internal, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        // Sort -log10 P ascending. The first entry has the largest rank. At ties, the
        // largest rank sets the common adjusted value. Raw P may already underflow.
        double[] keys = new double[internal ? (int)total : 1024];
        int n = 0;
        long limit = internal ? 32L << 30 : 256L << 20;
        try (var in = PlinkGlmInputs.limited(file, limit)) {
            String header = PlinkGlmInputs.line(in, 16384);
            if (header == null || !internal && !(header.equals("trait\tid\tp") || header.equals("trait\tid\tp\tfdr")))
                throw new IOException("Use tab-separated trait, id, p and optionally fdr (ignored) in this order");
            int width = header.split("\t", -1).length;
            Set<Pair> seen = new HashSet<>();
            for (String line; (line = PlinkGlmInputs.line(in, 16384)) != null;) {
                if (n == MAX) throw new IOException("Use at most eight million tests for global BH");
                String[] fields = line.split("\t", -1);
                if (fields.length != width) throw new IOException("Check association row width");
                double lp;
                if (internal) {
                    lp = Double.parseDouble(fields[13]);
                } else {
                    String trait = fields[0], id = fields[1];
                    if (trait.isBlank() || id.isBlank() || !trait.strip().equals(trait) || !id.strip().equals(id)
                            || !seen.add(new Pair(trait, id)))
                        throw new IOException("Supply a unique, unpadded trait and variant ID pair on each row");
                    double p = PlinkGlmInputs.numeric(fields[2]);
                    if (!(p > 0 && p <= 1)) throw new IOException("Require 0 < p <= 1. Restore unrounded probabilities");
                    lp = -Math.log10(p);
                }
                if (!Double.isFinite(lp) || lp < 0) throw new IOException("Invalid log probability");
                if (n == keys.length) keys = Arrays.copyOf(keys, Math.min(MAX, 2*n));
                keys[n++] = lp;
            }
        }
        if (n == 0 || total > 0 && total < n || internal && total != n)
            throw new IOException("Supply at least one test and a total no smaller than the number supplied");
        if (total == 0) total = n;
        if (total > n)
            warnings.add("WARNING. Partial family. Verify these are the smallest P values among all " + total
                    + " tests. Missing values are assigned P=1. The reported BH bounds can be conservative. "
                    + "Use the complete family for exact adjustment.");
        Arrays.sort(keys, 0, n);
        double[] adjusted = new double[n];
        double best = 0;
        for (int i = 0; i < n; i++) {
            best = Math.max(best, keys[i] - Math.log10((double)total / (n-i)));
            adjusted[i] = best;
        }
        int count = 0;
        try (var out = output(dir, "adjusted.tsv", "trait", "id", "p", "neg_log10_p", "fdr", "neg_log10_fdr");
             var in = PlinkGlmInputs.limited(file, limit)) {
            PlinkGlmInputs.line(in, 16384);
            for (String line; (line = PlinkGlmInputs.line(in, 16384)) != null;) {
                String[] f = line.split("\t", -1);
                double lp = internal ? Double.parseDouble(f[13]) : -Math.log10(PlinkGlmInputs.numeric(f[2]));
                int pos = Arrays.binarySearch(keys, 0, n, lp);
                if (pos < 0) throw new IOException("Association table changed during adjustment");
                double q = Math.pow(10, -adjusted[pos]);
                out.printRecord(f[0], f[internal ? 4 : 1], f[internal ? 12 : 2], lp, q == 0 ? "NA" : q, adjusted[pos]);
                count++;
            }
        }
        if (count != n) throw new IOException("Association count changed during adjustment");
        manifest.put("adjustment", "global-bh");
        manifest.put("adjusted_rows", n);
        manifest.put("family_size", total);
    }
}
