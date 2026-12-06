/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NanoSeqEfficiencyTest {
    @TempDir Path dir;

    private static final String HEADER = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:200\n";

    private static String alignment(String id, int flag, String chr, int pos, String cigar, String tag) {
        String bases = cigar.equals("3M17N3M") ? "AAAAAA" : "AAA";
        return id + "\t" + flag + "\t" + chr + "\t" + pos + "\t0\t" + cigar + "\t=\t1\t0\t"
                + bases + "\t*\tNM:i:0" + (tag == null ? "" : "\tRB:Z:" + tag) + "\n";
    }

    private String file(String name, String data) throws IOException {
        return Files.writeString(dir.resolve(name), data).toString();
    }

    private Map<String, String> inputs() throws IOException {
        StringBuilder sample = new StringBuilder(HEADER);
        for (int i = 0; i < 4; i++) {
            // The original excludes secondary/supplementary/QC-fail reads but retains the duplicate flag.
            sample.append(alignment("good" + i, i < 2 ? 147 : 83 + 1024, "chrB", 11, "3M", "two-strands"));
        }
        for (int i = 0; i < 12; i++) sample.append(alignment("orphan" + i, 83, "chrB", 21, "3M", "one-strand"));
        for (int bit : new int[] {256, 512, 2048, 4, 8}) {
            sample.append(alignment("excluded" + bit, 83 + bit, "chrB", 11, "3M", "excluded"));
        }
        sample.append(alignment("not-proper", 81, "chrB", 11, "3M", "excluded"));
        sample.append(alignment("no-tag-spanning", 99, "chrB", 1, "3M17N3M", null));
        sample.append(alignment("other-contig", 147, "chrA", 11, "3M", "ignore-in-RBs"));
        String dedup = HEADER + alignment("kept", 147, "chrB", 11, "3M", null)
                + alignment("kept2", 83, "chrB", 80, "3M", null) + alignment("kept3", 83, "chrA", 11, "3M", null);
        return new HashMap<>(Map.of("duplex", file("observed.sam", sample.toString()), "dedup", file("dedup.sam", dedup),
                "reference-index", file("ref.fa.fai", "chrB\t200\t6\t50\t51\nchrA\t200\t215\t50\t51\n")));
    }

    private Map<String, Double> metrics(Path out) throws IOException {
        Map<String, Double> result = new HashMap<>();
        for (String line : Files.readAllLines(out.resolve("efficiency.tsv"))) {
            if (line.startsWith("#")) continue;
            String[] f = line.split("\t");
            result.put(f[0], Double.valueOf(f[1]));
        }
        return result;
    }

    @Test void wholeGenomeCounterAndFirstFaiContigBundlesUseTheExactSourceFlags() throws Exception {
        var status = NanoSeqNative.efficiency(inputs(), dir);
        assertEquals("chrB", status.get("first_reference_contig"));
        assertEquals(32L, status.get("raw_bundle_reads"));
        var m = metrics(dir);
        assertEquals(18, m.get("NUM_READS_SEQUENCED"));
        assertEquals(3, m.get("NUM_UNIQUE_READS"));
        assertEquals(15./18, m.get("DUPLICATE_RATE"));
        assertEquals(2, m.get("TOTAL_RBS"));
        assertEquals(1, m.get("OK_RBS(2+2)"));
        assertEquals(7, m.get("READS_PER_RB"));
        assertEquals(0.4365234, m.get("F-EFF"));
        assertEquals(0.0625, m.get("EFFICIENCY"));
        assertEquals(List.of("RB:Z:one-strand\t0\t12", "RB:Z:two-strands\t2\t2"), Files.readAllLines(dir.resolve("bundles.tsv")));
    }

    @Test void panelCountsAnAlignmentOnceAcrossOverlappingBedsAndIncludesItsSpannedReference() throws Exception {
        var options = inputs();
        options.put("panel", file("targets.bed", "chrB\t9\t12\nchrB\t10\t16\n"));
        NanoSeqNative.efficiency(options, dir);
        var m = metrics(dir);
        assertEquals(18, m.get("NUM_READS_SEQUENCED"));
        assertEquals(5, m.get("ON+NEAR_SEQUENCED_READS"));
        assertEquals(1, m.get("ON+NEAR_UNIQUE_READS"));
        assertEquals(5./18, m.get("ON+NEAR_FRACTION"));
        assertEquals(.8, m.get("DUPLICATE_RATE"));
        assertEquals(1, m.get("TOTAL_RBS"));
        assertEquals(-.125, m.get("F-EFF"));
        assertEquals(.25, m.get("EFFICIENCY"));
        assertFalse(m.containsKey("NUM_UNIQUE_READS"));
    }

    @Test void missingTagsOrPanelCoverageFailAndLargeCountsUseOriginalRCat() throws Exception {
        var options = inputs();
        options.put("reference-index", file("wrong.fai", "missing\t200\t1\t50\t51\n"));
        assertTrue(assertThrows(IOException.class, () -> NanoSeqNative.efficiency(options, dir)).getMessage().contains("absent"));
        options.put("reference-index", file("real.fai", "chrB\t200\t1\t50\t51\n"));
        options.put("panel", file("empty.bed", "chrB\t150\t155\n"));
        assertTrue(assertThrows(IOException.class, () -> NanoSeqNative.efficiency(options, dir)).getMessage().contains("No eligible"));
        assertFalse(Files.exists(dir.resolve("efficiency.tsv")));
        assertEquals(12345678, NanoSeqEfficiency.rCountAsDouble(12345678));
        assertEquals(10000000, NanoSeqEfficiency.rCountAsDouble(10000002));
        assertEquals(100000000, NanoSeqEfficiency.rCountAsDouble(99999999));
    }
}
