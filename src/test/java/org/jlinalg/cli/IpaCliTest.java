/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class IpaCliTest {
    @TempDir Path dir;
    private int attempt;
    private static final String BASE = "contrast\tpathway\tneglog10_bh\tratio\tz_score\tmolecules";
    private static final String SIMPLE = BASE + "\n";
    private static final String FULL = BASE + "\tdown\tunchanged\tup\toutside\n";
    private static final String LINE = "C1\talpha\t2\t0.2\t-2\tG1,G2";
    private static final String COUNTS = "\t1/10 (10%)\t0/10 (0%)\t1/10 (10%)\t8/10 (80%)\n";

    private Path run(int exit, String table, String... settings) throws Exception {
        Path input = dir.resolve("input" + (++attempt) + ".tsv");
        Path output = dir.resolve("out" + attempt);
        if (table != null) Files.writeString(input, table);
        var args = new ArrayList<>(List.of("--input", input.toString(), "--out", output.toString()));
        Collections.addAll(args, settings);
        var buffer = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buffer, true, UTF_8)) {
            int code = IpaCli.run(args.toArray(String[]::new), stream, stream);
            String message = buffer.toString(UTF_8);
            assertEquals(exit, code, message);
            if (exit != 0) {
                String tag = exit == 3 ? "SKIP3" : "FAIL2";
                assertTrue(message.contains(tag), message);
                assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(tag));
                assertTrue(Files.readString(output.resolve("analysis-status.json")).contains(
                        exit == 3 ? "skipped" : "failed"));
                assertFalse(Files.exists(output.resolve("pathways.tsv")));
                assertFalse(Files.exists(output.resolve("work")));
            }
        }
        return output;
    }

    private static Map<String, Map<String, String>> read(Path output) throws IOException {
        var rows = new LinkedHashMap<String, Map<String, String>>();
        var format = CSVFormat.DEFAULT.builder().setDelimiter('\t').setHeader().setSkipHeaderRecord(true).get();
        try (var reader = Files.newBufferedReader(output.resolve("pathways.tsv"));
             var parser = format.parse(reader)) {
            assertTrue(parser.getHeaderNames().containsAll(List.of("contrast", "pathway", "rank",
                    "neglog10_bh", "bh", "z_score", "significant", "activation", "overlap",
                    "total", "ratio_match", "audit")));
            for (var row : parser) {
                assertTrue(row.isConsistent());
                String key = row.get("contrast") + "/" + row.get("pathway");
                assertNull(rows.put(key, row.toMap()), "Duplicate output pathway");
            }
        }
        return rows;
    }

    @Test void ranksHaveGapsAndAreLocalToEachContrast() throws Exception {
        var rows = read(run(0, SIMPLE + LINE + "\n"
                + "C2\talpha\t0\t0.1\t3\tG3\n"
                + "C1\tbeta\t4\t0.1\t1.99\tG3\n"
                + "C1\tgamma\t4.00\t0.1\t2\tG4\n"
                + "C1\tdelta\t1\t0.1\t-1.99\tG5\n"));
        assertEquals(5, rows.size());
        assertEquals("1", rows.get("C1/beta").get("rank"));
        assertEquals("1", rows.get("C1/gamma").get("rank"));
        assertEquals("3", rows.get("C1/alpha").get("rank"));
        assertEquals("4", rows.get("C1/delta").get("rank"));
        assertEquals("1", rows.get("C2/alpha").get("rank"));
        assertEquals(0.01, Double.parseDouble(rows.get("C1/alpha").get("bh")), 1e-15);
        assertEquals("true", rows.get("C1/alpha").get("significant"));
        assertEquals("NEGATIVE", rows.get("C1/alpha").get("activation"));
        assertEquals("SUBTHRESHOLD", rows.get("C1/beta").get("activation"));
        assertEquals("POSITIVE", rows.get("C1/gamma").get("activation"));
        assertEquals("SUBTHRESHOLD", rows.get("C1/delta").get("activation"));
        assertEquals("false", rows.get("C2/alpha").get("significant"));
        assertEquals("POSITIVE", rows.get("C2/alpha").get("activation"));
    }

    @Test void strictSignificanceAndInclusiveActivationHaveIndependentCutoffs() throws Exception {
        String input = SIMPLE + LINE + "\n"
                + "C1\tbeta\t2.001\t1\t2.5\tG1\n"
                + "C1\tgamma\t0\t0\t-2.5\tG1\n";
        var rows = read(run(0, input, "--alpha", "0.01", "--z", "2.5"));
        assertEquals("false", rows.get("C1/alpha").get("significant"));
        assertEquals("SUBTHRESHOLD", rows.get("C1/alpha").get("activation"));
        assertEquals("true", rows.get("C1/beta").get("significant"));
        assertEquals("POSITIVE", rows.get("C1/beta").get("activation"));
        assertEquals("NEGATIVE", rows.get("C1/gamma").get("activation"));
        var all = read(run(0, input, "--alpha", "1"));
        assertEquals("false", all.get("C1/gamma").get("significant"));
        assertEquals("true", all.get("C1/alpha").get("significant"));
    }

    @Test void missingScoresKeepRowsAndUnderflowDoesNotFabricateZero() throws Exception {
        var rows = read(run(0, SIMPLE
                + "C1\tfirst\t400\t0.2\t#NUM!\tG1,G2\n"
                + "C1\tsecond\t3\t0.1\tNaN\tG1\n"
                + "C1\tthird\t1\t0.1\tNA\tG1\n"
                + "C1\tfourth\t0\t0.1\t\tG1\n"));
        assertEquals(4, rows.size());
        for (var row : rows.values()) {
            assertEquals("UNAVAILABLE", row.get("activation"));
            assertEquals("NO_COUNTS", row.get("audit"));
            assertEquals("NA", row.get("total"));
            assertEquals("NA", row.get("ratio_match"));
        }
        assertEquals("#NUM!", rows.get("C1/first").get("z_score"));
        assertEquals("NaN", rows.get("C1/second").get("z_score"));
        assertEquals("true", rows.get("C1/first").get("significant"));
        assertEquals("NA", rows.get("C1/first").get("bh"));
        assertEquals("2", rows.get("C1/first").get("overlap"));
    }

    @Test void roundedRatiosAndAllMissingCategoryBlocksAreAccepted() throws Exception {
        var rows = read(run(0, FULL + LINE.replace("0.2", "0.2005") + COUNTS
                + LINE.replace("alpha", "beta") + "\tNA\tNA\tNA\tNA\n"
                + LINE.replace("alpha", "gamma") + "\t\t\t\t\n"));
        assertEquals(3, rows.size());
        var first = rows.get("C1/alpha");
        assertEquals("CONSISTENT", first.get("audit"));
        assertEquals("true", first.get("ratio_match"));
        assertEquals("10", first.get("total"));
        assertEquals("2", first.get("overlap"));
        assertEquals("NO_COUNTS", rows.get("C1/beta").get("audit"));
        assertEquals("NO_COUNTS", rows.get("C1/gamma").get("audit"));
    }

    @Test void discrepanciesWarnAndRetainAffectedPathways() throws Exception {
        Path output = run(0, FULL
                + LINE + COUNTS.replace("8/10 (80%)", "7/10 (70%)")
                + LINE.replace("alpha", "beta").replace("G1,G2", "G1") + COUNTS
                + LINE.replace("alpha", "gamma").replace("0.2", "0.20051") + COUNTS);
        var rows = read(output);
        assertEquals(3, rows.size());
        for (var row : rows.values()) assertEquals("REVIEW", row.get("audit"));
        assertEquals("false", rows.get("C1/gamma").get("ratio_match"));
        assertFalse(Files.readString(output.resolve("WARNINGS.md")).isBlank());
    }

    @Test void partialCategoriesAndDifferentDenominatorsFail() throws Exception {
        run(2, BASE + "\tdown\tunchanged\tup\n" + LINE + "\t1/10 (10%)\t0/10 (0%)\t1/10 (10%)\n");
        run(2, FULL + LINE + COUNTS.replace("0/10 (0%)", "NA"));
        run(2, FULL + LINE + COUNTS.replace("0/10 (0%)", "0/11 (0%)"));
    }

    @Test void rejectsDuplicateKeysMalformedMoleculesScoresAndRatios() throws Exception {
        run(2, SIMPLE + LINE + "\n" + LINE.replace("G1,G2", "G2") + "\n");
        for (String names : List.of("G1,G1", "G1,,G2", ",G2", "G1,"))
            run(2, SIMPLE + LINE.replace("G1,G2", names) + "\n");
        for (String z : List.of("Infinity", "#VALUE!", "missing"))
            run(2, SIMPLE + LINE.replace("-2", z) + "\n");
        run(2, SIMPLE + LINE.replace("\t2\t", "\t-1\t") + "\n");
        for (String ratio : List.of("-0.01", "1.0001"))
            run(2, SIMPLE + LINE.replace("0.2", ratio) + "\n");
    }

    @Test void invalidCutoffsFailAndMissingFileSkips() throws Exception {
        for (String alpha : List.of("0", "1.01", "NaN"))
            run(2, SIMPLE + LINE + "\n", "--alpha", alpha);
        for (String z : List.of("0", "-1", "Infinity"))
            run(2, SIMPLE + LINE + "\n", "--z", z);
        run(3, null);
    }
}
