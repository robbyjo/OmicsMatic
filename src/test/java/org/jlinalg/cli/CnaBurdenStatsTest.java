/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class CnaBurdenStatsTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private List<String[]> compare(Map<String,List<Integer>> counts) throws IOException {
        CnaBurdenStats.write(dir, counts, warnings);
        var lines = Files.readAllLines(dir.resolve("comparisons.tsv"));
        assertEquals("scope\tgroup1\tgroup2\tn\tprevalence_p\tburden_statistic\tburden_p"
                + "\tprevalence_holm\tburden_holm", lines.get(0));
        return lines.stream().skip(1).map(s -> s.split("\t",-1)).toList();
    }

    private static void check(String[] row, String prefix, double... expected) {
        assertEquals(9, row.length);
        assertEquals(prefix, String.join(" ", Arrays.copyOf(row,4)));
        for (int i=0; i<expected.length; i++) {
            if (Double.isNaN(expected[i])) assertEquals("NA", row[i+4]);
            else assertEquals(expected[i], Double.parseDouble(row[i+4]), 1e-12);
        }
    }

    // Synthetic references computed with R fisher.test, kruskal.test,
    // wilcox.test(exact=FALSE, correct=TRUE) and p.adjust(method="holm").
    @Test void tiedCountsHaveDistinctGlobalAndPairwiseEndpoints() throws IOException {
        var input = new LinkedHashMap<String,List<Integer>>();
        input.put("C",List.of(2,3,4,4,5,8));
        input.put("B",List.of(0,0,1,1,1,3));
        input.put("A",Collections.nCopies(6,0));
        var rows = compare(input);
        assertEquals(4, rows.size());
        check(rows.get(0),"global NA NA 18",0.0020567667626491064,13.605802047781564,
                0.001110548741735318,Double.NaN,Double.NaN);
        check(rows.get(1),"pair A B 12",0.06060606060606063,6,0.02688551185340809,
                0.12121212121212126,0.02688551185340809);
        check(rows.get(2),"pair A C 12",0.0021645021645021662,0,0.002724531790919405,
                0.006493506493506499,0.008173595372758215);
        check(rows.get(3),"pair B C 12",0.4545454545454545,1.5,0.009486875745623216,
                0.4545454545454545,0.018973751491246433);
    }

    @Test void smallUntiedSamplesUseTheContinuityCorrectedApproximation() throws IOException {
        var rows = compare(Map.of("A",List.of(0,1,2),"B",List.of(3,4,5,6)));
        check(rows.get(1),"pair A B 7",3.0/7,0,0.051829927217909674,3.0/7,0.051829927217909674);
    }

    @Test void missingPairsDoNotEnlargeHolmFamilies() throws IOException {
        var rows = compare(Map.of("A",Collections.nCopies(5,1),"B",Collections.nCopies(5,1),
                "C",List.of(0,0,0,0,1)));
        double na = Double.NaN;
        check(rows.get(1),"pair A B 10",na,na,na,na,na);
        for (int i=2; i<=3; i++) {
            check(rows.get(i), i==2 ? "pair A C 10" : "pair B C 10",
                    1.0/21,22.5,0.019964453305216123,2.0/21,0.039928906610432246);
        }
        assertTrue(warnings.stream().anyMatch(s -> s.contains("prevalence unavailable")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("burden unavailable")));
    }

    @Test void eventStatusCanBeConstantWhileBurdenVaries() throws IOException {
        var rows = compare(Map.of("A", List.of(1,2,3), "B",List.of(3,2,1)));
        check(rows.get(0),"global NA NA 6",Double.NaN,0,1,Double.NaN,Double.NaN);
        check(rows.get(1),"pair A B 6",Double.NaN,4.5,1,Double.NaN,1);
    }

    @Test void singleGroupReportsUnavailableGlobalTests() throws IOException {
        var rows = compare(Map.of("only",List.of(0,1)));
        assertEquals(1, rows.size());
        assertArrayEquals(new String[]{"global","NA","NA","2","NA","NA","NA","NA","NA"},rows.get(0));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("at least two")));
    }

    @Test void exactCapacityDoesNotSuppressTheRankTest() throws IOException {
        var large = new ArrayList<>(Collections.nCopies(50000,1));
        large.addAll(Collections.nCopies(50000,0));
        var rows = compare(Map.of("A",large,"B",List.of(0,1)));
        check(rows.get(1),"pair A B 100002",Double.NaN,100000,1,Double.NaN,1);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("capacity")));
    }

    @Test void invalidCountsFailBeforeWriting() {
        assertThrows(IOException.class, () -> compare(Map.of("X",List.of(0,-1))));
        assertThrows(IOException.class, () -> compare(Map.of("X", List.of())));
        assertFalse(Files.exists(dir.resolve("comparisons.tsv")));
    }
}
