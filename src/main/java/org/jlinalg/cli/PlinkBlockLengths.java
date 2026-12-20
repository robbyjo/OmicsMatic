/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Empirical ranks for inclusive block lengths. Use all blocks, including those above 100 kb. */
final class PlinkBlockLengths {
    private PlinkBlockLengths() {}

    private static final String COLUMNS = "\tLENGTH_BP\tN\tLESS\tEQUAL\tGREATER\tLE_FRACTION\tGE_FRACTION";
    private static final String TAIL_RULE = "GT_LE_5PCT counts longer blocks. GE_LE_5PCT includes equal lengths. "
            + "Each flag tests whether the count is at most 5% of all supplied blocks. Targets never augment the reference.";

    static void write(int[] lengths, Path targets, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        int[] sorted = lengths.clone();
        Arrays.sort(sorted);
        int distinct = 0, over100kb = 0;
        for (int i = 0; i < sorted.length; i++) {
            if (sorted[i] <= 0) throw new IOException("Expected positive observed block lengths in bp");
            if (i == 0 || sorted[i] != sorted[i - 1]) distinct++;
            if (sorted[i] > 100_000) over100kb++;
        }
        Map<String,Integer> queries = targets == null ? Map.of() : readTargets(targets);
        Path report = dir.resolve("lengths.tsv"), comparison = dir.resolve("target-lengths.tsv");
        if (Files.exists(report, LinkOption.NOFOLLOW_LINKS)
                || targets != null && Files.exists(comparison, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Length report already exists. Use a fresh output directory");
        try (var out = Files.newBufferedWriter(report, StandardOpenOption.CREATE_NEW)) {
            out.write("BLOCK" + COLUMNS + "\n");
            for (int i = 0; i < lengths.length; i++) {
                int value = lengths[i];
                out.write((i + 1) + "\t" + value + rank(sorted, value).counts() + "\n");
            }
        }

        int sensitive = 0;
        if (targets != null) {
            try (var out = Files.newBufferedWriter(comparison, StandardOpenOption.CREATE_NEW)) {
                out.write("TARGET" + COLUMNS + "\tGT_LE_5PCT\tGE_LE_5PCT\n");
                for (var entry : queries.entrySet()) {
                    Rank r = rank(sorted, entry.getValue());
                    String gt = r.upperFive(r.greater), ge = r.upperFive(r.greater + r.equal);
                    if (!gt.equals(ge)) sensitive++;
                    out.write(entry.getKey() + "\t" + entry.getValue() + r.counts() + "\t" + gt + "\t" + ge + "\n");
                }
            }
        }
        manifest.put("length_n", sorted.length);
        manifest.put("length_distinct", distinct);
        manifest.put("length_over_100kb", over100kb);
        manifest.put("length_targets", queries.size());
        manifest.put("length_target_tie_sensitive", sensitive);
        manifest.put("length_tail_rule", TAIL_RULE);
        if (sorted.length == 0)
            warnings.add("WARNING. No observed blocks. Fractions and upper-tail flags are NA. "
                    + "Check panel coverage, sample selection and block criteria before comparing lengths.");
        if (sensitive > 0)
            warnings.add("WARNING. Ties change the 5% decision for " + sensitive + " target(s). "
                    + "Review both flags in target-lengths.tsv and document the tie convention. " + TAIL_RULE);
    }

    private record Rank(int n, int less, int equal, int greater) {
        String counts() {
            return "\t" + n + "\t" + less + "\t" + equal + "\t" + greater + "\t"
                    + (n == 0 ? "NA\tNA" : (less + equal) / (double)n + "\t" + (greater + equal) / (double)n);
        }

        String upperFive(int count) {
            if (n == 0) return "NA";
            return count * 20L <= n ? "TRUE" : "FALSE";
        }
    }

    // Two insertion points avoid scanning a long run of equal values once for each member.
    private static Rank rank(int[] sorted, int value) {
        int lo = bound(sorted, value), hi = bound(sorted, (long)value + 1);
        return new Rank(sorted.length, lo, hi - lo, sorted.length - hi);
    }

    private static int bound(int[] sorted, long value) {
        int lo = 0, hi = sorted.length;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (sorted[mid] < value) lo = mid + 1;
            else hi = mid;
        }
        return lo;
    }

    private static Map<String,Integer> readTargets(Path file) throws IOException {
        var result = new LinkedHashMap<String,Integer>();
        try (var in = Files.newBufferedReader(file)) {
            if (!"TARGET\tLENGTH_BP".equals(in.readLine()))
                throw new IOException("Expected a tab-separated TARGET and LENGTH_BP header");
            long row = 1;
            for (String line; (line = in.readLine()) != null;) {
                row++;
                String[] f = line.split("\t", -1);
                if (f.length != 2 || f[0].isBlank() || !f[0].equals(f[0].strip())
                        || f[0].chars().anyMatch(Character::isISOControl))
                    throw new IOException("Expected a nonempty target label and length at row " + row);
                int bp;
                try {
                    if (!f[1].matches("[0-9]+")) throw new NumberFormatException();
                    bp = Integer.parseInt(f[1]);
                    if (bp == 0) throw new NumberFormatException();
                } catch (NumberFormatException e) {
                    throw new IOException("LENGTH_BP must be a positive 32-bit integer at row " + row);
                }
                if (result.putIfAbsent(f[0], bp) != null)
                    throw new IOException("Duplicate TARGET at row " + row + ". Use distinct labels");
            }
        }
        if (result.isEmpty()) throw new IOException("Supply one or more targets or omit the target file");
        return result;
    }
}
