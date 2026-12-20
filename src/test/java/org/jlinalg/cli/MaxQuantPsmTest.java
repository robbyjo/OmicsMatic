/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantPsmTest {
    @TempDir Path dir;

    // Synthetic msms rows. Exercise the analysis directly with the expected profile digest.
    // The CLI test below separately verifies that a substitute XML cannot pass the actual hash check.
    private static final String PROFILE = "14f059e455ddcf78e39cf1e70780889d36266c5ab64d22410c8b51aa773b61d8";
    private static final String HEADER = "id\tSequence\tModified sequence\tCharge\tFragmentation\tNeutral loss level"
            + "\tScore\tDelta score\tAll scores\tAll sequences\tAll modified sequences"
            + "\tMatches\tMasses\tMass deviations [Da]\tMass deviations [ppm]\tNumber of matches\n";
    private static final String ACETYL = "_(Acetyl (Protein N-term))PEPTIDER_";
    private static final String Y1 = "y1\t175.118\t0.000952\t5.436334357404721\t1";

    private static String row(int id, String delta, String scores, String sequences, String modified, String ions) {
        return id + "\tPEPTIDER\t_PEPTIDER_\t2\tHCD\tNone\t100\t" + delta + "\t" + scores + "\t"
                + sequences + "\t" + modified + "\t" + ions + "\n";
    }

    private static String simple(int id, String ions) {
        return row(id, "20", "100;80", "PEPTIDER;PEPTIDAR", "_PEPTIDER_;_PEPTIDAR_", ions);
    }

    private record Result(Path out, Map<String,Long> totals, List<String> warnings, Map<String,Object> manifest) {}

    private Result analyze(boolean all, String rows) throws IOException {
        Path input = Files.writeString(dir.resolve("msms.txt"), HEADER + rows);
        var r = new Result(Files.createTempDirectory(dir,"results"), new HashMap<>(), new ArrayList<>(), new HashMap<>());
        MaxQuantPsm.analyze(input, PROFILE, all, r.out(), r.totals(), r.warnings(), r.manifest());
        return r;
    }

    private static void delta(MaxQuantTable t, int id, String status, String best, String first, String agrees)
            throws IOException {
        assertTrue(t.next());
        assertEquals(id, t.id("id"));
        assertEquals(status, t.get("delta_status"));
        assertEquals(best, t.get("calculated_delta"));
        assertEquals(first, t.get("positional_delta"));
        assertEquals(agrees, t.get("positional_match"));
    }

    @Test void distinguishesTiesVariantsReorderingAndUnavailableDeltas() throws IOException {
        var r = analyze(false,
                row(0, "0", "100;100", "PEPTIDER;PEPTIDAR", "_PEPTIDER_;_PEPTIDAR_", Y1)
                + row(1, "20", "100;99;80", "PEPTIDER;PEPTIDER;PEPTIDAR",
                        "_PEPTIDER_;" + ACETYL + ";_PEPTIDAR_", Y1)
                + row(2, "20", "100;60;80", "PEPTIDER;PEPTIDVR;PEPTIDAR",
                        "_PEPTIDER_;_PEPTIDVR_;_PEPTIDAR_", Y1)
                + row(3, "100", "100", "PEPTIDER", "_PEPTIDER_", Y1)
                + row(4, "1", "100;99", "PEPTIDER;PEPTIDER", "_PEPTIDER_;" + ACETYL, Y1)
                + row(5, "10", "90;80", "PEPTIDAR;PEPTIDER", "_PEPTIDAR_;_PEPTIDER_", Y1)
                + row(6, "19.994", "100;80", "PEPTIDER;PEPTIDAR", "_PEPTIDER_;_PEPTIDAR_", Y1));
        try (var t = new MaxQuantTable(r.out().resolve("psm.tsv"))) {
            delta(t, 0, "OK", "0.0", "0.0", "true");
            delta(t, 1, "OK", "20.0", "20.0", "true");
            delta(t, 2, "OK", "20.0", "40.0", "false");
            delta(t, 3, "NO_DISTINCT_RUNNER_UP", "", "", "");
            assertEquals("100.0", t.get("reported_delta"));
            delta(t, 4, "NO_DISTINCT_RUNNER_UP", "", "", "");
            delta(t, 5, "LEADER_MISMATCH", "", "", "");
            assertEquals("false", t.get("leading_score_match"));
            delta(t, 6, "DISCREPANCY", "20.0", "20.0", "false");
            assertEquals("19.994", t.get("reported_delta"));
            assertFalse(t.next());
        }
        assertEquals(7L, r.totals().get("psms"));
        assertEquals(4L, r.totals().get("delta_compared"));
        assertEquals(2L, r.totals().get("no_distinct_runner_up"));
        assertEquals(1L, r.totals().get("leader_mismatch"));
        assertEquals(1L, r.totals().get("score_discrepancies"));
        assertEquals(1L, r.totals().get("delta_discrepancies"));
        assertEquals(2L, r.totals().get("positional_discrepancies"));
        assertEquals(11L, r.totals().get("comparisons"));
        assertTrue(r.warnings().stream().anyMatch(s -> s.contains("2 PSMs lack a distinct runner-up")));
        assertTrue(r.warnings().stream().anyMatch(s -> s.contains("psm.tsv")));
        assertEquals(1, Files.readAllLines(r.out().resolve("exceptions.tsv")).size());
    }

    @Test void classifiesMassAndPpmIndependentlyAndOnlyExpandsDetailOnRequest() throws IOException {
        String rows = simple(7, "y1;b2;c2;b5\t175.118;456.266;100;350\t0.000952;-0.0004345;0;0"
                + "\t5.436334357404721;-0.9522953715595727;0;0\t4")
                + simple(9, "y1;a2\t175.12;240\t-0.001048;0\t5.984467793513019;0\t2")
                        .replace("_PEPTIDER_", ACETYL);
        var compact = analyze(false, rows);
        var full = analyze(true, rows);
        assertFalse(Files.exists(compact.out().resolve("ions.tsv")));
        for (String file : List.of("psm.tsv","exceptions.tsv"))
            assertEquals(-1L, Files.mismatch(compact.out().resolve(file), full.out().resolve(file)));
        assertEquals(compact.totals(), full.totals());
        assertEquals(6L, full.totals().get("ions"));
        assertEquals(3L, full.totals().get("matched"));
        assertEquals(1L, full.totals().get("discrepancies"));
        assertEquals(1L, full.totals().get("ambiguous"));
        assertEquals(1L, full.totals().get("unsupported"));
        assertEquals(1L, full.totals().get("inconsistent_ppm"));
        assertEquals(6L, full.totals().get("comparisons")); // four unique masses and two deltas
        assertEquals(1e-4, full.manifest().get("fragment_mz_absolute_limit"));
        assertEquals(1e-7, full.manifest().get("ppm_identity_absolute_limit"));
        assertTrue(full.warnings().stream().anyMatch(s -> s.contains("exceptions.tsv")));
        var all = Files.readAllLines(full.out().resolve("ions.tsv"));
        assertEquals(7, all.size());
        assertEquals(List.of(all.get(0), all.get(3), all.get(4), all.get(5), all.get(6)),
                Files.readAllLines(full.out().resolve("exceptions.tsv")));

        try (var t = new MaxQuantTable(full.out().resolve("ions.tsv"))) {
            assertTrue(t.next());
            assertEquals("y1", t.get("ion"));
            assertEquals(175.118952, t.number("export_theory_mz"), 1e-10);
            assertEquals(5.4363343574, t.number("derived_ppm"), 1e-9);
            assertTrue(t.next());
            assertEquals("b2", t.get("ion"));
            assertEquals(456.2655655, t.number("export_theory_mz"), 1e-10);
            assertEquals(-0.95229537156, Double.parseDouble(t.get("derived_ppm")), 1e-9);
            assertEquals("true", t.get("consistent_ppm"));
            assertTrue(t.next());
            assertEquals("UNSUPPORTED_SERIES", t.get("status"));
            assertEquals("", t.get("calculated_mz"));
            assertTrue(t.next());
            assertEquals("DISCREPANCY", t.get("status"));
            assertEquals(4, t.id("ion_index"));
            assertTrue(t.next());
            assertEquals(9, t.id("id"));
            assertEquals("OK", t.get("status"));
            assertEquals("false", t.get("consistent_ppm"));
            assertTrue(t.next());
            assertEquals("AMBIGUOUS_NTERM_LABEL", t.get("status"));
            assertEquals("", t.get("calculated_mz"));
            assertEquals("", t.get("residual_mz"));
            assertTrue(t.get("alternative_mz").contains("ACETYL_ONLY="));
            assertTrue(t.get("alternative_mz").contains("ACETYL_PLUS_PROFILE_TAG="));
            assertFalse(t.next());
        }
    }

    @Test void noComparisonWhenOnlyUnsupportedIonsAndOneCandidateAreReported() throws IOException {
        var r = analyze(false, row(0, "100", "100", "PEPTIDER", "_PEPTIDER_", "z2\t100\t0\t0\t1"));
        assertEquals(0L, r.totals().get("comparisons"));
        assertEquals(1L, r.totals().get("unsupported"));
        assertEquals(0L, r.totals().get("matched"));
        try (var t = new MaxQuantTable(r.out().resolve("psm.tsv"))) {
            assertTrue(t.next());
            assertEquals("", t.get("y1_mz"));
            assertEquals("", t.get("calculated_delta"));
        }
    }

    @Test void rejectsMalformedListsDuplicateIdsAndInvalidMeasurements() {
        String valid = simple(42, Y1);
        for (String invalid : List.of(valid + valid, valid.replace("HCD", "ETD"),
                valid.replace("100;80", "100;80;70"), valid.replace("PEPTIDER;PEPTIDAR", "PEPTIDER"),
                valid.replace("_PEPTIDER_;_PEPTIDAR_", "_PEPTIDER_;"),
                valid.replace("100;80", "100;NaN"), valid.replace("175.118", "0"),
                valid.replace("0.000952", "-180"), valid.replace("5.436334357404721", "Infinity"),
                simple(42, "y1;y2\t100\t0;0\t0;0\t2"), simple(42, "y1;y2\t100;200\t0\t0;0\t2"),
                simple(42, "y1;y2\t100;200\t0;0\t0\t2"), simple(42, "y1;\t100;200\t0;0\t0;0\t2"))) {
            var error = assertThrows(IOException.class, () -> analyze(false, invalid), invalid);
            assertTrue(error.getMessage().contains("msms.txt line"), error::getMessage);
        }
    }

    @Test void cliRefusesUnpinnedXmlWithoutPublishingPartialResults() throws IOException {
        Path input = Files.writeString(dir.resolve("msms.txt"), HEADER + simple(0,Y1));
        Path profile = Files.writeString(dir.resolve("mqpar.xml"), "<MaxQuantParams/>");
        Path output = dir.resolve("out");
        var console = new ByteArrayOutputStream();
        try (var log = new PrintStream(console)) {
            assertEquals(2, MaxQuantTmtCli.run(new String[]{"fragments", "--msms", input.toString(),
                    "--mqpar", profile.toString(), "--all-ions", "true", "--out", output.toString()}, log, log));
        }
        assertTrue(console.toString().contains("FAIL2"));
        String warning = Files.readString(output.resolve("WARNINGS.md"));
        assertTrue(warning.contains("original P144 mqpar.xml"));
        assertTrue(warning.contains("Licensed search skipped"));
        for (String file : List.of("psm.tsv", "ions.tsv", "exceptions.tsv", "summary.tsv", "run"))
            assertFalse(Files.exists(output.resolve(file)), file);
    }
}
