/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.StringJoiner;
import java.util.regex.Pattern;

/** Compare the longest whole blocks overlapping or contained in a closed autosomal interval. */
final class PlinkBlockRegion {
    private static final Pattern REGION = Pattern.compile("([1-9]|1[0-9]|2[0-2]):([1-9][0-9]{0,9})-([1-9][0-9]{0,9})");
    private static final String HEADER = "RULE\tCHR\tSTART_BP\tEND_BP\tMATCHES\tLONGEST_BLOCKS\tMAX_BP\tN"
            + "\tGREATER\tEQUAL\tGT_FRACTION\tGE_FRACTION\tGT_LE_5PCT\tGE_LE_5PCT\tMEAN_BP\tP95_NEAREST_RANK_BP\n";
    private static final String CONVENTION = "Descriptive comparison across all supplied block lengths in bp. "
            + "The mean includes every block. P95 uses the ordered observation at one-based rank ceil(0.95 N). "
            + "GT counts strictly longer blocks. GE includes ties. Each flag tests whether that fraction is at most 5%.";
    private final int chromosome, start, end;
    private final Selection overlap = new Selection("OVERLAP");
    private final Selection contained = new Selection("CONTAINED");
    private int observed;

    PlinkBlockRegion(String region) throws IOException {
        var fields = REGION.matcher(region == null ? "" : region);
        if (!fields.matches())
            throw new IOException("Expected --region CHR:START-END with chromosome 1 to 22 and positive 1-based positions");
        try {
            chromosome = Integer.parseInt(fields.group(1));
            start = Integer.parseInt(fields.group(2));
            end = Integer.parseInt(fields.group(3));
        } catch (NumberFormatException ex) {
            throw new IOException("Region positions must fit positive 32-bit integers");
        }
        if (end < start) throw new IOException("Region END must be at least START");
    }

    void observe(int block, int chr, int bp1, int bp2) {
        observed++;
        if (chr != chromosome || bp1 > end || bp2 < start) return;
        int bp = bp2 - bp1 + 1;
        overlap.add(block, bp);
        if (bp1 >= start && bp2 <= end) contained.add(block, bp);
    }

    void write(int[] lengths, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (lengths.length != observed) throw new IOException("Supply one length per observed block in report order");
        long total = 0;
        for (int bp : lengths) {
            if (bp <= 0) throw new IOException("Expected positive observed block lengths in bp");
            total += bp;
        }
        String summary = "NA\tNA";
        if (observed > 0) {
            int[] sorted = lengths.clone();
            Arrays.sort(sorted);
            // ceil(19 N / 20) equals N - floor(N / 20) exactly.
            summary = total / (double)observed + "\t" + sorted[observed - observed / 20 - 1];
        }
        var notes = new ArrayList<String>();
        if (observed == 0) notes.add("WARNING. No observed blocks. Check coverage and selection before comparing regions.");
        String coordinates = chromosome + "\t" + start + "\t" + end;
        String rows = overlap.row(coordinates, lengths, summary, notes) + contained.row(coordinates, lengths, summary, notes);
        Files.writeString(dir.resolve("region.tsv"), HEADER + rows, StandardOpenOption.CREATE_NEW);
        manifest.put("region", chromosome + ":" + start + "-" + end);
        manifest.put("region_n", observed);
        manifest.put("region_overlap_matches", overlap.count);
        manifest.put("region_contained_matches", contained.count);
        manifest.put("region_length_convention", CONVENTION);
        warnings.addAll(notes);
    }

    private static final class Selection {
        private final String rule;
        private final List<Integer> winners = new ArrayList<>();
        private int count, longest;

        Selection(String rule) { this.rule = rule; }

        void add(int block, int bp) {
            count++;
            if (bp > longest) {
                longest = bp;
                winners.clear();
            }
            if (bp == longest) winners.add(block);
        }

        String row(String coords, int[] lengths, String summary, List<String> notes) throws IOException {
            int n = lengths.length;
            String prefix = rule + "\t" + coords + "\t" + count + "\t";
            if (count == 0) {
                if (n != 0) notes.add("WARNING. No block meets the " + rule
                        + " rule. Check the chromosome, coordinates, genome build and panel coverage.");
                return prefix + "NA\tNA\t" + n + "\tNA\tNA\tNA\tNA\tNA\tNA\t" + summary + "\n";
            }
            var ids = new StringJoiner(",");
            for (int id : winners) {
                if (id < 1 || id > n || lengths[id - 1] != longest)
                    throw new IOException("Regional block ID or length disagrees with the block report");
                ids.add(Integer.toString(id));
            }
            int greater = 0, equal = 0;
            for (int bp : lengths) {
                if (bp > longest) greater++;
                else if (bp == longest) equal++;
            }
            int ge = greater + equal;
            boolean strict = 20L * greater <= n, inclusive = 20L * ge <= n;
            if (strict != inclusive) notes.add("WARNING. For " + rule
                    + ", counting equal lengths changes the 5% decision. Check both flags in region.tsv.");
            return prefix + ids + "\t" + longest + "\t" + n + "\t" + greater + "\t" + equal
                    + "\t" + greater / (double)n + "\t" + ge / (double)n
                    + "\t" + (strict ? "TRUE" : "FALSE") + "\t" + (inclusive ? "TRUE" : "FALSE")
                    + "\t" + summary + "\n";
        }
    }
}
