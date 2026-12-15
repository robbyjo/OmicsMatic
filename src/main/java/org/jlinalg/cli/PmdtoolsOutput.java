/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Checks stdout against its mode-specific structure and the original stderr counters. */
final class PmdtoolsOutput {
    private PmdtoolsOutput() {}

    static boolean contains(Path log, String needle) throws IOException {
        try (var lines = Files.lines(log)) { return lines.anyMatch(s -> s.contains(needle)); }
    }

    static void verify(String op, Path output, Path log, Map<String, String> options,
                       Map<String, Object> manifest, List<String> warnings) throws IOException {
        var stats = new LinkedHashMap<String, Long>();
        long unsupported = 0;
        try (var reader = Files.newBufferedReader(log)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.contains("cigar found:") && line.contains("has been excluded")) unsupported++;
                if (line.startsWith("\" ") && line.contains(": ")) {
                    int end = line.lastIndexOf(": ");
                    stats.put(line.substring(2, end), Long.parseLong(line.substring(end + 2).strip()));
                }
            }
        }
        if (!stats.containsKey("passed seqs") || !stats.containsKey("no MD field"))
            throw new IOException("Original PMDtools returned no final counters. Inspect original.log");
        long rows = 0;
        try (var reader = Files.newBufferedReader(output)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (op.equals("terminal") || op.equals("filter")) {
                    if (line.startsWith("@")) continue;
                    if (line.split("\t", 12).length < 11) throw new IOException("Invalid filtered SAM output");
                } else if (op.equals("score")) {
                    String[] fields = line.strip().split("\\s+");
                    if (fields.length != 4) throw new IOException("Expected four PMD score fields");
                    for (String field : fields) FollowupSupport.finite(field, "PMD likelihood or score");
                } else if (op.equals("deamination")) {
                    String[] f = line.strip().split("\\s+");
                    if (rows == 0) {
                        if (!List.of(f).equals(List.of("z", "CT", "CA", "CG", "CC", "GA", "GT", "GC", "GG")))
                            throw new IOException("Unexpected upstream deamination header");
                        rows++;
                        continue;
                    }
                    if (f.length != 9 || Long.parseLong(f[0]) != rows - 1)
                        throw new IOException("Incomplete upstream deamination table");
                    for (int i = 1; i < f.length; i++) FollowupSupport.finite(f[i], "damage fraction");
                } else if (op.equals("first")) {
                    String[] f = line.strip().split("\\s+");
                    if (f.length != 3 || !f[0].equals("C>T_at_1st_position_and_SE:"))
                        throw new IOException("Unexpected upstream first-position statistic");
                    FollowupSupport.finite(f[1], "damage frequency");
                    if (!f[2].equals("NA")) FollowupSupport.finite(f[2], "standard error");
                }
                rows++;
            }
        }
        if (op.equals("deamination")) rows--;
        long expected = switch (op) {
            case "deamination" -> Integer.parseInt(options.getOrDefault("range", "30"));
            case "first" -> 1L;
            default -> stats.get("passed seqs");
        };
        if (rows != expected) throw new IOException("Original output row count disagrees with the requested profile or upstream counters");
        if (rows == 0) warnings.add("No alignment passed. Inspect the input MD tags, library orientation and filters.");
        if (stats.get("no MD field") > 0) warnings.add("Original PMDtools skipped " + stats.get("no MD field")
                + " alignments without an MD tag. Use the matching reference with samtools calmd to restore missing annotations.");
        if (unsupported > 0) warnings.add("Original PMDtools excluded " + unsupported + " alignments for unsupported CIGAR operators. See original.log.");
        manifest.put("upstream_counters", stats);
        manifest.put("output_rows", rows);
        manifest.put("output_sha256", FollowupSupport.hash(output));
    }
}
