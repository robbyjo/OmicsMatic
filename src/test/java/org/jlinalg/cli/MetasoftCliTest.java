/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MetasoftCliTest {
    @TempDir Path directory;

    private int analyze(String target, String text, String... extra) throws Exception {
        Path input = Files.writeString(directory.resolve(target + ".txt"), text);
        var args = new ArrayList<>(List.of("analyze", "--input", input.toString(), "--out", directory.resolve(target).toString()));
        args.addAll(Arrays.asList(extra));
        try (var stream = new PrintStream(OutputStream.nullOutputStream())) {
            return MetasoftCli.run(args.toArray(String[]::new), stream, stream);
        }
    }

    private String[] fields(String target, int i) throws Exception {
        return Files.readAllLines(directory.resolve(target).resolve("results.tsv")).get(i).split("\t", -1);
    }

    @Test void observedTwoStudyDepressionMarker() throws Exception {
        assertEquals(0, analyze("observed", "rs58276399 0.0177711534851187 0.020682 0.00316623 0.00454617\n"));
        String[] row = fields("observed", 1);
        assertEquals(15, row.length);
        assertEquals("2", row[1]);
        assertEquals(0.00383938, Double.parseDouble(row[3]), 5e-9);
        assertEquals(0.387207, Double.parseDouble(row[2]), 5e-7);
        assertEquals(0.747694, Double.parseDouble(row[9]), 5e-7);
        assertEquals(0.475686, Double.parseDouble(row[12]), 5e-7);
        assertEquals(0.490383, Double.parseDouble(row[13]), 5e-7);
        assertEquals("NA", row[8]);
        assertTrue(Files.readString(directory.resolve("observed/WARNINGS.md")).contains("--pvalue-table"));
    }

    @Test void opposingEqualPrecisionSignalsYieldPositiveVarianceAndLikelihoodRatio() throws Exception {
        assertEquals(0, analyze("opposing", "opposing -2 1 2 1\n"));
        String[] row = fields("opposing", 1);
        assertEquals(1, Double.parseDouble(row[2]), 1e-14);
        assertEquals(0, Double.parseDouble(row[6]), 1e-14);
        assertEquals(2, Double.parseDouble(row[7]), 1e-14);
        assertEquals(8, Double.parseDouble(row[12]), 1e-14);
        assertEquals(87.5, Double.parseDouble(row[11]), 1e-12);
        assertEquals(7, Double.parseDouble(row[14]), 1e-14);
        assertEquals(6 - 2 * Math.log(4), Double.parseDouble(row[10]), 1e-12);
    }

    @Test void preservesOrderedDuplicatesCommentLinesAndMissingStudySlots() throws Exception {
        assertEquals(0, analyze("gaps", "# comment\nsame 1 1 NA 2 1 1\nsame NA N/A 1 2\nnone NA NA\n"));
        assertEquals("2", fields("gaps", 1)[1]);
        assertEquals("same", fields("gaps", 2)[0]);
        assertEquals("1", fields("gaps", 2)[1]);
        assertEquals("NA", fields("gaps", 2)[3]);
        assertEquals("0", fields("gaps", 3)[1]);
        assertEquals("NA", fields("gaps", 3)[13]);
        String warning = Files.readString(directory.resolve("gaps/WARNINGS.md"));
        assertTrue(warning.contains("1 study pairs"));
        assertTrue(warning.contains("2 rows have fewer than two"));
    }

    @Test void fiftyOneStudyAsymptoticPRequiresNoTable() throws Exception {
        assertEquals(0, analyze("many", "many" + " 0.5 1".repeat(51) + "\n"));
        String[] row = fields("many", 1);
        double statistic = 51 * 0.25;
        assertEquals(statistic, Double.parseDouble(row[9]), 1e-12);
        assertEquals(0, Double.parseDouble(row[10]), 1e-12);
        assertEquals(0.5 * (Double.parseDouble(row[2]) + Math.exp(-statistic / 2)),
                Double.parseDouble(row[8]), 1e-13);
        assertFalse(Files.exists(directory.resolve("many/WARNINGS.md")));
    }

    @Test void invalidFieldsOrCalibrationPublishNoPartialResults() throws Exception {
        for (String bad : List.of("x 0 1 2", "x 1 NaN 2 2", "x 0 0 1 1", "x 1 Infinity 0 1")) {
            String name = "fail" + Math.abs(bad.hashCode());
            assertEquals(2, analyze(name, "valid 1 1 1 1\n" + bad));
            assertFalse(Files.exists(directory.resolve(name).resolve("results.tsv")));
        }
        Path wrong = Files.writeString(directory.resolve("wrong"), "unrelated\n");
        assertEquals(2, analyze("wrongtable", "x 1 1 1 1", "--pvalue-table", wrong.toString()));
        assertEquals(3, analyze("missingtable", "x 1 1 1 1", "--pvalue-table", directory.resolve("absent").toString()));
    }
}
