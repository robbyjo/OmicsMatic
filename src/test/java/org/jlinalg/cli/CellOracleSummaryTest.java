/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class CellOracleSummaryTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private Map<String, Long> run(String text) throws IOException {
        Path input = Files.writeString(dir.resolve("input.tsv"), text);
        return CellOracleSummary.summarize(input, dir, warnings);
    }

    private List<String> lines(String file) throws IOException {
        return Files.readAllLines(dir.resolve(file + ".tsv"));
    }

    private String[] row(String file, String id) throws IOException {
        return lines(file).stream().filter(s -> s.startsWith(id + "\t"))
                .findFirst().orElseThrow().split("\t", -1);
    }

    @Test void rowMomentsAndNotebookEntropy() throws IOException {
        var totals = run("condition\tSuture Mes1\tSuture Mes2\tCranialMes\n"
                + "A_with_suffix_KO\t1\t3e0\t+5.0\nB_OE\t-4\t-4\t-4\n");
        assertEquals(2L, totals.get("conditions"));
        assertEquals(3L, totals.get("clusters"));
        assertEquals(6L, totals.get("observed"));
        assertEquals(0L, totals.get("missing"));
        assertEquals(1L, totals.get("undefined_row_z"));
        assertEquals("condition\tmode\tobserved\tmissing\tmean\tsd\tmax\tentropy\tselected",
                lines("row-stats").get(0));
        String[] first = row("row-stats", "A_with_suffix_KO");
        assertArrayEquals(new String[]{"A_with_suffix_KO","KO","3","0","3.0","2.0","5.0"},
                Arrays.copyOf(first, 7));
        assertEquals(-1.155245300928739, Double.parseDouble(first[7]), 1e-13);
        assertEquals("true", first[8]);
        assertEquals(27.631021115928547, Double.parseDouble(row("row-stats", "B_OE")[7]), 1e-13);
        assertEquals(List.of("condition\tSuture Mes1\tSuture Mes2\tCranialMes",
                "A_with_suffix_KO\t-1.0\t0.0\t1.0", "B_OE\tNA\tNA\tNA"), lines("row-z"));
    }

    @Test void missingScoresPropagateInEntropyAndNeverFillRankings() throws IOException {
        var totals = run("condition\tx\ty\tz\nA_KO\t1\t\t3\nB_KO\t2\tNA\t\nC_KO\tNA\t\tNA\n");
        assertEquals(6L, totals.get("missing"));
        assertEquals(3L, totals.get("undefined_entropy"));
        assertEquals(2L, totals.get("undefined_row_z"));
        assertEquals(5L, totals.get("undefined_column_z"));
        assertEquals(6L, totals.get("insufficient_groups"));
        assertEquals(3L, totals.get("ranked"));
        assertEquals(2L, totals.get("ko_selected"));
        assertEquals(0L, totals.get("oe_selected"));
        assertArrayEquals(new String[]{"A_KO","KO","2","1","2.0",Double.toString(Math.sqrt(2)),
                "3.0","NA","true"}, row("row-stats","A_KO"));
        assertArrayEquals(new String[]{"B_KO","KO","1","2","2.0","NA","2.0","NA","true"},
                row("row-stats","B_KO"));
        assertArrayEquals(new String[]{"C_KO","KO","0","3","NA","NA","NA","NA","false"},
                row("row-stats","C_KO"));
        assertEquals("NA", row("row-z", "A_KO")[2]);
        assertEquals(-1 / Math.sqrt(2), Double.parseDouble(row("row-z", "A_KO")[1]), 1e-14);
        assertTrue(lines("selection").contains("KO\ty\t0\t3\t0\tfalse"));
        assertTrue(lines("selection").contains("OE\tx\t0\t0\t0\tfalse"));
        assertEquals(List.of("mode\tcluster\trank\tcondition\tscore", "KO\tx\t1\tB_KO\t2.0",
                "KO\tx\t2\tA_KO\t1.0", "KO\tz\t1\tA_KO\t3.0"), lines("top"));
        assertEquals(3, lines("selected-z").size());
        String notes = String.join("\n", warnings);
        assertTrue(notes.contains("entropy is NA") && notes.contains("fewer than five"));
    }

    @Test void selectedColumnDenominatorIsPerModeUnion() throws IOException {
        var totals = run("condition\ta\tb\nA_KO\t1\t60\nA_OE\t200\t7\nB_KO\t2\t50\n"
                + "C_KO\t3\t40\nD_KO\t4\t30\nE_KO\t5\t20\nF_KO\t6\t10\n"
                + "G_KO\t-500\t-1000\nB_OE\t100\t7\n");
        assertEquals(7L, totals.get("ko_conditions"));
        assertEquals(6L, totals.get("ko_selected"));
        assertEquals(2L, totals.get("oe_selected"));
        assertEquals(14L, totals.get("ranked"));
        assertEquals(1L, totals.get("undefined_column_z"));
        assertEquals(2L, totals.get("insufficient_groups"));
        assertEquals("KO\ta\t1\tF_KO\t6.0", lines("top").get(1));
        assertEquals("KO\tb\t1\tA_KO\t60.0", lines("top").get(6));
        assertEquals("OE\ta\t1\tA_OE\t200.0", lines("top").get(11));
        assertEquals("false", row("row-stats","G_KO")[8]);
        assertEquals(List.of("condition","A_KO","A_OE","B_KO","C_KO","D_KO","E_KO","F_KO","B_OE"),
                lines("selected-z").stream().map(s -> s.split("\t")[0]).toList());
        String[] a = row("selected-z","A_KO");
        assertEquals(-1.3363062095621219, Double.parseDouble(a[1]), 1e-14);
        assertEquals(1.3363062095621219, Double.parseDouble(a[2]), 1e-14);
        assertEquals(1 / Math.sqrt(2), Double.parseDouble(row("selected-z","A_OE")[1]), 1e-14);
        assertEquals("NA", row("selected-z","B_OE")[2]);
    }

    @Test void cutoffTieUsesSourceOrderAndPreservesSignedZero() throws IOException {
        var totals = run("condition\tc\nB_KO\t5\nA_KO\t5\nC_KO\t3\nD_KO\t1\nZ_KO\t-0\nE_KO\t0\n");
        assertEquals(1L, totals.get("tied_groups"));
        assertEquals(1L, totals.get("cutoff_ties"));
        assertEquals(5L, totals.get("ko_selected"));
        assertEquals("KO\tc\t1\tB_KO\t5.0", lines("top").get(1));
        assertEquals("KO\tc\t5\tZ_KO\t-0.0", lines("top").get(5));
        assertTrue(lines("selection").contains("KO\tc\t6\t0\t5\ttrue"));
        assertEquals("false", row("row-stats", "E_KO")[8]);
        assertTrue(warnings.stream().anyMatch(w -> w.contains("Input order")));
    }

    @Test void emptyScoresKeepHeadersAndRecordInsufficientCoverage() throws IOException {
        var totals = run("condition\tx\ty\nA_KO\t\tNA\nB_OE\tNA\tNA\n");
        assertEquals(0L, totals.get("ranked"));
        assertEquals(0L, totals.get("observed"));
        assertEquals(4L, totals.get("insufficient_groups"));
        assertEquals(List.of("condition\tx\ty"), lines("selected-z"));
        assertEquals(1, lines("top").size());
        assertFalse(warnings.isEmpty());
    }

    @Test void invalidInputRejectedBeforeWriting() {
        for (String data : List.of("", "condition\nA_KO\n", "condition\tx\n", "id\tx\nA_KO\t1",
                "condition\tx\tx\nA_OE\t1\t2", "condition\t\nA_OE\t1", "condition\tx\nA_KO\t1\nA_KO\t2",
                "condition\tx\nA\t1", "condition\tx\n_OE\t1", "condition\tx\nA_KO\t1\t",
                "condition\tx\nA_KO", "condition\tx\nA_KO\tNaN", "condition\tx\nA_KO\t-Infinity",
                "condition\tx\nA_KO\t1e309", "condition\tx\nA_OE\t0x1.0p0", "condition\tx\nA_OE\t1.0d")) {
            assertThrows(IOException.class, () -> run(data), data);
            assertFalse(Files.exists(dir.resolve("top.tsv")));
            assertFalse(Files.exists(dir.resolve("row-stats.tsv")));
        }
    }

    @Test void preserveExistingOutput() throws IOException {
        Path file = Files.writeString(dir.resolve("top.tsv"), "existing");
        assertThrows(FileAlreadyExistsException.class, () -> run("condition\tx\nA_OE\t5\n"));
        assertEquals("existing", Files.readString(file));
    }
}
