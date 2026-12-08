/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SpageEvaluateTest {
    @TempDir Path dir;

    private List<String> evaluate(String observed, String predicted) throws Exception {
        var truth = Files.writeString(dir.resolve("measured.tsv"), observed);
        var estimates = Files.writeString(dir.resolve("predictions.tsv"), predicted);
        var warnings = new ArrayList<String>();
        SpageEvaluate.run(Map.of("measured",truth.toString(),"predictions",estimates.toString()),
                dir, new HashMap<>(), warnings);
        return warnings;
    }

    @Test void alignsCellsAndGenesAveragesTiesAndRetainsUndefinedValues() throws Exception {
        String measured = "cell\tunused\tTie\tMissing\tConstant\n"
                + "c\t2\t1\t3\t4\na\t0\t0\t1\t4\nb\t0\t0\t2\t4\nd\t3\t3\t4\t4\n";
        String predictions = "cell\tConstant\tTie\tMissing\n"
                + "a\t2\t0\t1\nb\t2\t1\t2\nc\t2\t1\tNA\nd\t2\t2\t4\n";
        assertEquals(1, evaluate(measured, predictions).size());
        var rows = Files.readAllLines(dir.resolve("gene-accuracy.tsv"));
        assertEquals("Constant\t4\t4\tNA\tCONSTANT", rows.get(1));
        assertEquals("Tie", rows.get(2).split("\t")[0]);
        assertEquals(5.0/6.0, Double.parseDouble(rows.get(2).split("\t")[3]), 1e-13);
        assertEquals("Missing\t4\t3\tNA\tMISSING_VALUE", rows.get(3));
        assertTrue(Files.readAllLines(dir.resolve("summary.tsv")).get(1).endsWith("\tNA"));
    }

    @Test void twoCellsRetainRankDirection() throws Exception {
        assertTrue(evaluate("cell\tg\na\t0\nb\t2\n","cell\tg\nb\t-2\na\t0\n").isEmpty());
        assertTrue(Files.readString(dir.resolve("gene-accuracy.tsv")).contains("\t-1.0\tOK"));
    }

    @Test void disallowsSilentCellOrGeneMismatches() {
        assertThrows(IOException.class, () -> evaluate("cell\tg\na\t0\n","cell\tg\nb\t0\n"));
        assertThrows(IOException.class, () -> evaluate("cell\tg\na\t0\n","cell\th\na\t0\n"));
        assertThrows(IOException.class, () -> evaluate("cell\tg\na\t0\na\t1\n","cell\tg\na\t0\n"));
    }
}
