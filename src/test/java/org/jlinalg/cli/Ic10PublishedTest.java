/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class Ic10PublishedTest {
    @TempDir Path dir;

    private static List<String> fields(String id, String group, String pam, String ic) {
        var row = new ArrayList<>(Collections.nCopies(17, ""));
        row.set(0, id);
        row.set(1, group);
        row.set(15, pam);
        row.set(16, ic);
        return row;
    }

    private static Ic10Published.Counts newCounts() throws IOException {
        var counts = new Ic10Published.Counts();
        counts.accept(1, List.of("Synthetic study"));
        counts.accept(4, fields("ID", "Recruitment", "PAM50", "IntClust"));
        return counts;
    }

    private static Ic10Published.Counts synthetic(int missingP) throws IOException {
        var counts = newCounts();
        for (int id = 1; id <= 1364; id++) {
            boolean p = id <= 904;
            boolean na = p ? id <= missingP : id <= 904 + 61;
            String pam = na ? "NA" : (p ? "Basal" : "LumA");
            String ic = na ? "NA" : (p ? "10" : "1");
            counts.accept(id + 4, fields(Integer.toString(id), p ? "P" : "R", pam, ic));
        }
        counts.accept(1370, List.of("Footnote"));
        return counts;
    }

    @Test void emitsAllStrataAndPreservesMissingPairsAndEmptyCells() throws Exception {
        synthetic(94).write(dir);
        assertEquals(List.of("recruitment\ttotal\tpaired\tmissing", "ALL\t1364\t1209\t155",
                "P\t904\t810\t94", "R\t460\t399\t61"), Files.readAllLines(dir.resolve("published-summary.tsv")));
        var rows = Files.readAllLines(dir.resolve("published-counts.tsv"));
        assertEquals(199, rows.size());
        assertEquals("recruitment\tpam50\tintclust\tn", rows.get(0));
        assertTrue(rows.containsAll(List.of("ALL\tNA\tNA\t155", "ALL\tBasal\t10\t810", "ALL\tLumA\t1\t399",
                "P\tNA\tNA\t94", "R\tNA\tNA\t61", "P\tLumA\t1\t0", "R\tLumA\t1\t399", "P\tBasal\t10\t810",
                "R\tBasal\t10\t0", "ALL\tNormal\tNA\t0")));
    }

    @Test void requiresOriginalWorkbookEvenBeforeParsing() throws IOException {
        Path file = Files.writeString(dir.resolve("input.xlsx"), "unrecognized");
        var failure = assertThrows(IOException.class,
                () -> Ic10Published.run(file, dir, new HashMap<>(), new ArrayList<>()));
        assertTrue(failure.getMessage().contains("SHA-256"));
        assertFalse(Files.exists(dir.resolve("published-counts.tsv")));
    }

    @Test void checksHeaderAndSequentialIdentifiers() throws IOException {
        var counts = new Ic10Published.Counts();
        var first = fields("1", "R", "Her2", "5");
        assertThrows(IOException.class, () -> counts.accept(5, first));
        assertThrows(IOException.class, () -> counts.accept(4, fields("ID", "Recruitment", "IntClust", "PAM50")));
        var table = newCounts();
        assertThrows(IOException.class, () -> table.accept(4, fields("ID", "Recruitment", "PAM50", "IntClust")));
        assertThrows(IOException.class, () -> table.accept(6, fields("2", "P", "Normal", "1")));
        table.accept(5, first);
        assertThrows(IOException.class, () -> table.accept(6, first));
    }

    @Test void rejectsUnknownLabelsAndHalfMissingPairs() throws IOException {
        var counts = newCounts();
        for (var row : List.of(fields("1", "ALL", "Normal", "8"), fields("1", "R", "Her2", "11"),
                fields("1", "P", "HER2", "3"), fields("1", "P", "NA", "1"),
                fields("1", "R", "Normal", "NA"), fields("1", "P", "", "")))
            assertThrows(IOException.class, () -> counts.accept(5, row));
        assertThrows(IOException.class, () -> counts.accept(5, List.of("1", "P")));
    }

    @Test void rejectsIncompleteOrInconsistentCohortsBeforeExport() throws IOException {
        var truncated = newCounts();
        var changed = synthetic(93);
        assertThrows(IOException.class, () -> truncated.write(dir));
        assertThrows(IOException.class, () -> changed.write(dir));
        assertFalse(Files.exists(dir.resolve("published-summary.tsv")));
        assertFalse(Files.exists(dir.resolve("published-counts.tsv")));
    }
}
