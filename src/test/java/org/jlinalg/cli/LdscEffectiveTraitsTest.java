/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscEffectiveTraitsTest {
    @TempDir Path stage;

    private Map<String,String> fit(String content, String alpha) throws IOException {
        Path file = stage.resolve("traits.tsv");
        Path out = Files.createTempDirectory(stage, "fit");
        Files.writeString(file, content);
        var options = new HashMap<>(Map.of("matrix", file.toString()));
        if (alpha != null) options.put("alpha", alpha);
        LdscEffectiveTraits.run(options, out, new HashMap<>(), new ArrayList<>());
        try (var table = PhmTables.open(out.resolve("summary.tsv"), "effective_traits")) {
            return table.getRecords().get(0).toMap();
        }
    }

    @Test void independenceAndCompleteDependenceIncludeSingleTraitAndNegativeRg() throws Exception {
        assertEquals("1.0", fit("trait\tA\nA\t1\n", null).get("effective_traits"));
        var identity = fit("trait\tA\tB\nA\t1\t0\nB\t0\t1\n", null);
        assertEquals("2.0", identity.get("effective_traits"));
        assertEquals("NA", identity.get("alpha_over_effective_traits"));
        var singular = fit("trait\tA\tB\nB\t-1\t1\nA\t1\t-1\n", ".05");
        assertEquals("VALID", singular.get("matrix_status"));
        assertEquals(1, Double.parseDouble(singular.get("effective_traits")), 1e-14);
        assertEquals(.05, Double.parseDouble(singular.get("alpha_over_effective_traits")), 1e-15);
    }

    @Test void closedFormTwoBlocksSubtractEveryEigenvalueAboveOne() throws Exception {
        String matrix = "trait\tA\tB\tC\tD\nD\t0\t0\t.3\t1\nB\t.6\t1\t0\t0\n"
                + "C\t0\t0\t1\t.3\nA\t1\t.6\t0\t0\n";
        var summary = fit(matrix, "5e-8");
        assertEquals("2", summary.get("eigenvalues_over_one"));
        assertEquals(3.1, Double.parseDouble(summary.get("effective_traits")), 1e-14);
        assertEquals(5e-8 / 3.1, Double.parseDouble(summary.get("alpha_over_effective_traits")), 1e-22);
        Path spectrum;
        try (var files = Files.walk(stage)) {
            spectrum = files.filter(p -> p.getFileName().toString().equals("eigenvalues.tsv")).findFirst().orElseThrow();
        }
        try (var table = PhmTables.open(spectrum, "rank", "eigenvalue", "excess_over_one")) {
            var rows = table.getRecords();
            assertArrayEquals(new double[]{1.6, 1.3, .7, .4},
                    rows.stream().mapToDouble(r -> Double.parseDouble(r.get("eigenvalue"))).toArray(), 1e-14);
        }
    }

    @Test void inconsistentEstimatesKeepRawSpectrumAndWithholdThreshold() throws Exception {
        var indefinite = fit("trait\tA\tB\tC\nA\t1\t.9\t.9\nB\t.9\t1\t-.9\nC\t.9\t-.9\t1\n", ".05");
        assertEquals("INDEFINITE", indefinite.get("matrix_status"));
        assertEquals(-.8, Double.parseDouble(indefinite.get("minimum_eigenvalue")), 1e-14);
        assertEquals(1.2, Double.parseDouble(indefinite.get("effective_traits")), 1e-14);
        assertEquals("NA", indefinite.get("alpha_over_effective_traits"));
        var outside = fit("trait\tA\tB\nA\t1\t1.02\nB\t1.02\t1\n", ".05");
        assertEquals("OUT_OF_RANGE", outside.get("matrix_status"));
        assertEquals("1", outside.get("out_of_range_pairs"));
        assertEquals("NA", outside.get("alpha_over_effective_traits"));
    }

    @Test void rejectsUnusableOrAmbiguousMatricesAndInvalidAlpha() {
        for (String rows : List.of("A\t1\t.2\nB\t.1\t1\n", "A\t0\t.2\nB\t.2\t1\n",
                "A\t1\t0\nA\t0\t1\n", "A\t1\t0\n", "X\t1\t0\nB\t0\t1\n", "A\t1\tNA\nB\tNA\t1\n"))
            assertThrows(IOException.class, () -> fit("trait\tA\tB\n" + rows, null));
        assertThrows(IOException.class, () -> fit("trait\tA\nA\t1\n", "0"));
        assertThrows(IOException.class, () -> fit("trait\tA\nA\t1\n", "1.1"));
    }
}
