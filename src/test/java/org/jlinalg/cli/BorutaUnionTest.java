/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class BorutaUnionTest {
    @TempDir Path tmp;
    private static final String HEADER = "iteration\tfeature\trank\tsupport\tweak\n";
    private static final String CONFIRMED = "1\tX1\t1\ttrue\tfalse\n";
    private static final String REJECTED = "1\tX2\t2\tfalse\tfalse\n";
    private static final String GOOD = HEADER + CONFIRMED + REJECTED;
    private static final List<String> TWO = List.of("a", "b");
    private final List<String> warnings = new ArrayList<>();

    private Path check(String input, List<String> names, int repeats, boolean two, Set<String> keep)
            throws IOException {
        Path scratch = Files.createTempDirectory(tmp, "worker");
        Files.writeString(scratch.resolve("ranks.tsv"), input);
        Path dir = Files.createTempDirectory(tmp, "output");
        BorutaUnion.accept(scratch, dir, names, repeats, two, keep, warnings);
        return dir;
    }

    private void invalid(String input) {
        assertThrows(IOException.class, () -> check(input, TWO, 1, false, Set.of()));
    }

    @Test void unionsAcrossRunsAndRetainsPreservedColumnsInInputOrder() throws Exception {
        String input = HEADER + CONFIRMED + "1\tX2\t2\tfalse\ttrue\n1\tX3\t3\tfalse\tfalse\n"
                + "2\tX1\t2\tfalse\tfalse\n2\tX2\t1\ttrue\tfalse\n2\tX3\t3\tfalse\tfalse\n";
        Path dir = check(input, List.of("a", "b", "c"), 2, false, Set.of("c"));
        assertEquals(List.of("feature\tconfirmed_runs\trank_two_runs\tweak_runs\tpreserved\tselected",
                        "a\t1\t1\t0\tfalse\ttrue", "b\t1\t1\t1\tfalse\ttrue", "c\t0\t0\t0\ttrue\ttrue"),
                Files.readAllLines(dir.resolve("features.tsv")));
        assertEquals(input.replace("X1", "a").replace("X2", "b").replace("X3", "c"),
                Files.readString(dir.resolve("ranks.tsv")));
        assertTrue(warnings.isEmpty());
    }

    @Test void rankTwoWithoutWeakSupportCanBeRejected() throws Exception {
        Path ordinary = check(GOOD, TWO, 1, false, Set.of());
        assertTrue(Files.readString(ordinary.resolve("features.tsv")).endsWith("b\t0\t1\t0\tfalse\tfalse\n"));
        Path extended = check(GOOD, TWO, 1, true, Set.of());
        assertTrue(Files.readString(extended.resolve("features.tsv")).endsWith("b\t0\t1\t0\tfalse\ttrue\n"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("rejected")));
    }

    @Test void allSelectedSupportsDoNotTurnWeakIntoConfirmed() throws Exception {
        String input = HEADER + CONFIRMED + "1\tX2\t2\ttrue\ttrue\n";
        Path dir = check(input, TWO, 1, false, Set.of());
        assertTrue(Files.readString(dir.resolve("features.tsv")).endsWith("b\t0\t1\t1\tfalse\tfalse\n"));
        invalid(input.replace("2\ttrue\ttrue", "2\tfalse\ttrue"));
    }

    @Test void allowsTiedRejectedRanksAndAnIterationWithoutConfirmations() throws Exception {
        String input = HEADER + "1\tX1\t2\tfalse\tfalse\n" + REJECTED
                + "2\tX1\t1\ttrue\tfalse\n2\tX2\t2\tfalse\tfalse\n";
        Path dir = check(input, TWO, 2, false, Set.of());
        assertTrue(Files.readString(dir.resolve("features.tsv")).contains("b\t0\t2\t0\tfalse\tfalse"));
    }

    @Test void noAdditionalPredictorIsAnActionableFailure() {
        String input = HEADER + "1\tX1\t2\tfalse\tfalse\n" + REJECTED;
        IOException e = assertThrows(IOException.class, () -> check(input, TWO, 1, false, Set.of()));
        assertTrue(e.getMessage().contains("Check"));
        assertThrows(IOException.class, () -> check(GOOD, TWO, 1, false, Set.of("a")));
    }

    @Test void rejectsUnknownPreservedAndBadDimensions() {
        assertThrows(IOException.class, () -> check(GOOD, TWO, 1, false, Set.of("other")));
        assertThrows(IOException.class, () -> check(GOOD, List.of("a", "a"), 1, false, Set.of()));
        assertThrows(IOException.class, () -> check(GOOD, TWO, 0, false, Set.of()));
        assertThrows(IOException.class, () -> check(GOOD, TWO, 101, false, Set.of()));
        assertThrows(IOException.class, () -> check(GOOD, TWO, 2, false, Set.of()));
    }

    @Test void rejectsHeaderOrderAndShapeErrors() {
        for (String s : List.of("", HEADER, HEADER + CONFIRMED, GOOD + "\n", GOOD + REJECTED,
                GOOD.replace("weak", "tentative"), GOOD.replace("X2", "X1"), GOOD.replace("X1", "X2"),
                GOOD.replace("1\tX2", "2\tX2"), GOOD.replace("1\tX1", "01\tX1"),
                GOOD.replace("X2\t", "X2\t\t"), GOOD.replace("X2\t2\t", "X2\t")))
            invalid(s);
    }

    @Test void rejectsMalformedRanksAndInconsistentSupport() {
        for (String rank : List.of("0", "+2", "02", "2.0", "3", "5", "-1", "2147483648", "NaN"))
            invalid(GOOD.replace("X2\t2", "X2\t" + rank));
        for (String s : List.of(GOOD.replace("true", "True"), GOOD.replace("true", "1"),
                GOOD.replace("false", "false "), GOOD.replace("true", "false"),
                GOOD.replace("true\tfalse", "true\ttrue"), GOOD.replace("false\tfalse", "true\tfalse")))
            invalid(s);
        for (String row : List.of("2\ttrue\ttrue", "3\tfalse\ttrue", "2\tfalse\ttrue")) {
            String third = row.equals("2\tfalse\ttrue") ? "2" : "3";
            String input = HEADER + CONFIRMED + "1\tX2\t" + row + "\n1\tX3\t" + third + "\tfalse\tfalse\n";
            assertThrows(IOException.class, () -> check(input, List.of("a", "b", "c"), 1, false, Set.of()));
        }
    }

    @Test void escapesNamesInBothTables() throws Exception {
        String name = "marker \"alpha\"";
        Path dir = check(GOOD, List.of(name, "other"), 1, false, Set.of());
        for (String file : List.of("ranks.tsv", "features.tsv")) {
            try (var in = Files.newBufferedReader(dir.resolve(file));
                 var table = CSVFormat.TDF.parse(in)) {
                assertEquals(name, table.getRecords().get(1).get(file.equals("ranks.tsv") ? 1 : 0));
            }
        }
    }
}
