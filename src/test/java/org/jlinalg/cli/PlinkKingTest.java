/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.UUID;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkKingTest {
    @TempDir Path dir;
    private Path prefix, keep, groups;
    private static final String GROUPS = "FID\tIID\tGROUP\n0\tD\tX\n0\tA\tY\nF\tB\tY\nF\tA\tX\n";
    private static final List<String> IDS = List.of("F\tA", "F\tB", "0\tA", "0\tD");

    @BeforeEach void panel() throws IOException {
        prefix = dir.resolve("panel");
        Files.writeString(Path.of(prefix + ".fam"), "F A 0 0 1 -9\nF B 0 0 2 -9\n0 A 0 0 1 -9\n"
                + "0 D 0 0 2 -9\nH Z 0 0 1 -9\nH M 0 0 2 -9\n");
        // Raw BED codes by sample. 0/A duplicates F/A, H/Z is homozygous and H/M has no calls.
        // F/B and F/A disagree on which of the last two sites is missing.
        String[] calls = {"2200012", "2222021", "2200012", "2033331", "0000000", "1111111"};
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{0x6c, 0x1b, 1});
        for (int v = 0; v < calls[0].length(); v++) {
            bim.append("1 rs").append(v).append(" 0 ").append(10 + v).append(" A G\n");
            for (int start = 0; start < calls.length; start += 4) {
                int packed = 0;
                for (int i = start; i < Math.min(start + 4, calls.length); i++)
                    packed |= (calls[i].charAt(v) - '0') << (2 * (i - start));
                bed.write(packed);
            }
        }
        Files.writeString(Path.of(prefix + ".bim"), bim);
        Files.write(Path.of(prefix + ".bed"), bed.toByteArray());
        keep = Files.writeString(dir.resolve("samples"), "0 D\n0 A\nF B\nF A\n");
        groups = Files.writeString(dir.resolve("groups.tsv"), GROUPS);
    }

    private Path run(int expected, String cutoff, String boundary, String... extra) throws Exception {
        Path out = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--task", "king", "--bfile", prefix.toString(),
                "--out", out.toString(), "--no-config", "--no-log"));
        if (cutoff != null) args.addAll(List.of("--cutoff", cutoff));
        if (boundary != null) args.addAll(List.of("--boundary", boundary));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log.toString(UTF_8));
            for (String name : List.of("pairs.tsv", "keep.tsv", "remove.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
            if (expected == 3) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
        }
        return out;
    }

    private static Map<String,Map<String,String>> rows(Path out) throws IOException {
        var result = new LinkedHashMap<String,Map<String,String>>();
        try (var table = PhmTables.open(out.resolve("pairs.tsv"))) {
            assertEquals(List.of("FID1", "IID1", "FID2", "IID2", "SCOPE", "FORMULA", "NSNP",
                    "HETHET", "IBS0", "HET1_HOM2", "HOM1_HET2", "NUMERATOR", "DENOMINATOR",
                    "KINSHIP", "CUTOFF", "COMPARISON", "DECISION"), table.getHeaderNames());
            for (var row : table) {
                assertTrue(row.isConsistent());
                String id = row.get("FID1") + "/" + row.get("IID1") + " "
                        + row.get("FID2") + "/" + row.get("IID2");
                assertNull(result.put(id, row.toMap()), id);
            }
        }
        return result;
    }

    private static void decision(Map<String,String> row, String comparison, String decision) {
        assertNotNull(row);
        assertEquals(comparison, row.get("COMPARISON"));
        assertEquals(decision, row.get("DECISION"));
    }

    @Test void jointCountsAndExactDecisionsIgnoreBatchBoundaries() throws Exception {
        var all = rows(run(0, "0.25", "gt", "--keep", keep.toString()));
        assertEquals(List.of("F/B F/A", "0/A F/A", "0/A F/B", "0/D F/A", "0/D F/B", "0/D 0/A"),
                List.copyOf(all.keySet()));
        for (String size : List.of("1", "4"))
            assertEquals(all, rows(run(0, "0.25", "gt", "--batch-pairs", size, "--keep", keep.toString())));
        var pair = all.get("F/B F/A");
        assertEquals("pooled", pair.get("SCOPE"));
        assertEquals("minimum", pair.get("FORMULA"));
        assertEquals("5", pair.get("NSNP"));
        assertEquals("2", pair.get("HETHET"));
        assertEquals("2", pair.get("HET1_HOM2"));
        assertEquals("0", pair.get("HOM1_HET2"));
        assertEquals("2", pair.get("NUMERATOR"));
        assertEquals("8", pair.get("DENOMINATOR"));
        assertEquals(0.25, Double.parseDouble(pair.get("KINSHIP")), 0);
        decision(pair, "EQUAL", "PASS");
        var negative = all.get("0/D 0/A");
        assertEquals("3", negative.get("IBS0"));
        assertEquals("1", negative.get("HOM1_HET2"));
        assertEquals(-2.75, Double.parseDouble(negative.get("KINSHIP")), 0);
        decision(negative, "BELOW", "PASS");
        decision(all.get("0/A F/A"), "ABOVE", "FLAG");
    }

    @Test void thresholdsThatRoundToTheSameDoubleRemainDistinct() throws Exception {
        Files.writeString(keep, "F B\nF A\n");
        decision(rows(run(0, "2.5e-1", "ge", "--keep", keep.toString())).get("F/B F/A"), "EQUAL", "FLAG");
        decision(rows(run(0, "0.24999999999999999999", "gt", "--keep", keep.toString())).get("F/B F/A"),
                "ABOVE", "FLAG");
        decision(rows(run(0, "0.25000000000000000001", "ge", "--keep", keep.toString())).get("F/B F/A"),
                "BELOW", "PASS");
    }

    @Test void pedigreeAndCohortMembershipAreIndependent() throws Exception {
        var all = rows(run(0, "0.0884", "gt", "--keep", keep.toString(), "--groups", groups.toString(),
                "--cross-cutoff", "0.354", "--formula", "pedigree"));
        var cross = all.get("F/B F/A");
        assertEquals("cross", cross.get("SCOPE"));
        assertEquals("average", cross.get("FORMULA"));
        assertEquals("6", cross.get("DENOMINATOR"));
        assertEquals(1.0 / 3, Double.parseDouble(cross.get("KINSHIP")), 1e-14);
        decision(cross, "BELOW", "PASS");
        var within = all.get("0/A F/B");
        assertEquals("within", within.get("SCOPE"));
        assertEquals("minimum", within.get("FORMULA"));
        decision(within, "ABOVE", "FLAG");
        assertEquals("minimum", all.get("0/D 0/A").get("FORMULA"));
        decision(all.get("0/A F/A"), "ABOVE", "FLAG");
    }

    @Test void pruningRetainsOneDuplicateAndBothIsolatedSamplesInFamOrder() throws Exception {
        var out = run(0, "0.354", "gt", "--keep", keep.toString(), "--selection", "prune");
        var removed = Files.readAllLines(out.resolve("remove.tsv"));
        assertEquals(2, removed.size());
        assertEquals("FID\tIID", removed.get(0));
        assertTrue(List.of("F\tA", "0\tA").contains(removed.get(1)));
        var expected = new ArrayList<>(IDS);
        expected.remove(removed.get(1));
        expected.add(0, "FID\tIID");
        assertEquals(expected, Files.readAllLines(out.resolve("keep.tsv")));
        for (var row : rows(out).values()) {
            if (expected.contains(row.get("FID1") + "\t" + row.get("IID1"))
                    && expected.contains(row.get("FID2") + "\t" + row.get("IID2")))
                assertEquals("PASS", row.get("DECISION"));
        }
    }

    @Test void unresolvedEdgesSuppressSelectionButPreserveAssessablePairs() throws Exception {
        var out = run(0, "0.354", "gt", "--selection", "prune", "--batch-pairs", "2");
        var all = rows(out);
        assertEquals(15, all.size());
        decision(all.get("0/A F/A"), "ABOVE", "FLAG");
        decision(all.get("H/Z F/A"), "ZERO_HETEROZYGOSITY", "UNRESOLVED");
        decision(all.get("H/M H/Z"), "NO_JOINT_CALLS", "UNRESOLVED");
        assertEquals("NA", all.get("H/Z F/A").get("KINSHIP"));
        assertEquals("NA", all.get("H/M H/Z").get("KINSHIP"));
        assertFalse(Files.exists(out.resolve("keep.tsv")));
        assertFalse(Files.exists(out.resolve("remove.tsv")));
        var warning = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.contains("unresolved") || warning.contains("unassessable"), warning);
    }

    @Test void noUsablePairsOrMissingInputsSkipAnalysis() throws Exception {
        for (String subset : List.of("H M\nF A\n", "H Z\nF B\n", "F B\n", "missing missing\n")) {
            Files.writeString(keep, subset);
            run(3, "0.177", "gt", "--keep", keep.toString());
        }
        run(3, "0.177", "gt", "--groups", dir.resolve("absent").toString(), "--cross-cutoff", "0.354");
        prefix = dir.resolve("absent");
        run(3, "0.177", "gt");
    }

    @Test void groupCoverageMustBeCompleteAndUnambiguous() throws Exception {
        for (String invalid : List.of(GROUPS.replace("0\tD\tX\n", ""), GROUPS + "F\tA\tX\n",
                GROUPS.replace("FID\tIID", "IID\tFID"), GROUPS.replace("0\tD\tX", "0\tD\t"))) {
            Files.writeString(groups, invalid);
            run(2, "0.1", "gt", "--keep", keep.toString(), "--groups", groups.toString(), "--cross-cutoff", "0.3");
        }
    }

    @Test void malformedSettingsDoNotPublishResults() throws Exception {
        run(2, null, "gt");
        run(2, "0.1", null);
        run(2, "0.1", "lt");
        run(2, "0.1", "gt", "--groups", groups.toString());
        run(2, "0.1", "gt", "--cross-cutoff", "0.354");
        run(2, "0.1", "gt", "--formula", "unknown");
        run(2, "0.1", "gt", "--selection", "unknown");
        run(2, "0.1", "gt", "--batch-pairs", "0");
        for (String cutoff : List.of("-0.1", "0.5001", "NaN", "Infinity", "0.2x"))
            run(2, cutoff, "gt");
    }

    @Test void lateMalformedMarkerAndTruncatedGenotypesFail() throws Exception {
        Path bim = Path.of(prefix + ".bim");
        String before = Files.readString(bim);
        Files.writeString(bim, before.replace("1 rs6", "X rs6"));
        run(2, "0.177", "gt");
        Files.writeString(bim, before);
        Path bed = Path.of(prefix + ".bed");
        var bytes = Files.readAllBytes(bed);
        Files.write(bed, java.util.Arrays.copyOf(bytes, bytes.length - 1));
        run(2, "0.177", "gt");
    }
}
