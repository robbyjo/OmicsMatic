/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class MetileneFilter {
    private MetileneFilter() {}
    private static double number(String token, String name, double min, double max) {
        double value = Double.parseDouble(token);
        if (!Double.isFinite(value) || value < min || value > max)
            throw new IllegalArgumentException(name + " outside [" + min + ", " + max + "]: " + token);
        return value;
    }

    static void filter(Map<String,String> options, Path work, Map<String,Object> manifest,
                       List<String> warnings) throws IOException {
        Path calls = Path.of(FollowupSupport.required(options, "calls"));
        String profile = options.getOrDefault("profile", "original");
        if (!Set.of("original", "p174-discovery", "p174").contains(profile))
            throw new IllegalArgumentException("--profile must be original, p174-discovery or p174");
        boolean strictDiff = profile.equals("p174");
        double maxQ = number(options.getOrDefault("max-q", strictDiff ? "0.01" : "0.05"), "--max-q", 0, Double.MAX_VALUE);
        double minDiff = number(options.getOrDefault("min-difference", "0.10"), "--min-difference", 0, 1);
        int minCpGs = Integer.parseInt(options.getOrDefault("min-cpgs", "10"));
        long minLength = Long.parseLong(options.getOrDefault("min-length", profile.equals("original") ? "0" : "1"));
        if (minCpGs < 0 || minLength < 0) throw new IllegalArgumentException("Minimum CpG count and length must be nonnegative");
        long tested = 0, retained = 0, higher = 0, lower = 0;
        try (var reader = FollowupSupport.textReader(calls);
             var result = Files.newBufferedWriter(work.resolve("filtered.tsv"));
             var bed = Files.newBufferedWriter(work.resolve("differences.bedGraph"))) {
            String line;
            while ((line = reader.readLine()) != null) {
                tested++;
                try {
                    String[] f = line.split("\t", -1);
                    if (f.length != 10 || f[0].isBlank())
                        throw new IllegalArgumentException("expected ten tab-separated metilene fields without a header");
                    long start = Long.parseLong(f[1]), end = Long.parseLong(f[2]);
                    int cpg = Integer.parseInt(f[5]);
                    if (start < 0 || end < start || cpg < 0) throw new IllegalArgumentException("invalid interval or CpG count");
                    double q = number(f[3], "q", 0, 1), diff = number(f[4], "group A minus B", -1, 1);
                    number(f[8], "group A mean", 0, 1);
                    number(f[9], "group B mean", 0, 1);
                    double absolute = Math.abs(diff);
                    if (q >= maxQ || (strictDiff ? absolute <= minDiff : absolute < minDiff)
                            || cpg < minCpGs || end - start < minLength) continue;
                    result.write(String.join("\t", f[0], f[1], f[2], f[3], f[4], f[5], f[8], f[9]));
                    result.write('\n');
                    bed.write(String.join("\t", f[0], f[1], f[2], f[4]));
                    bed.write('\n');
                    retained++;
                    if (diff > 0) higher++;
                    if (diff < 0) lower++;
                } catch (IllegalArgumentException ex) {
                    throw new IOException(calls + " line " + tested + ": " + ex.getMessage(), ex);
                }
            }
        }
        try (var summary = VariantScoreAnalysis.output(work, "summary.tsv", "tested", "retained", "higher_in_a", "lower_in_a", "equal")) {
            summary.printRecord(tested, retained, higher, lower, retained - higher - lower);
        }
        manifest.put("calls_sha256", FollowupSupport.hash(calls));
        manifest.put("profile", profile);
        manifest.put("q_strict_upper", maxQ);
        manifest.put("difference_boundary", strictDiff ? ">" : ">=");
        manifest.put("min_absolute_difference", minDiff);
        manifest.put("min_cpgs_inclusive", minCpGs);
        manifest.put("min_length_inclusive", minLength);
        manifest.put("tested", tested);
        manifest.put("retained", retained);
        if (retained == 0) warnings.add("No rows satisfied the selected thresholds. Consult summary.tsv and verify the source uses fractions and adjusted P values.");
    }
}
