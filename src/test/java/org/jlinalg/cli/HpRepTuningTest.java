/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.Map;
import java.util.Objects;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class HpRepTuningTest {
    private static HpRepTuning.Result select(String profile, int seed) {
        double[][] a = new double[18][12];
        double[][] b = new double[18][12];
        for (int r = 0; r < a.length; r++) {
            for (int c = 0; c < a[r].length; c++) {
                a[r][c] = (3*r + 5*c) % 7 < 2 ? 0 : (3*r + 7*c) % 17 + 1;
                if (profile.equals("concordant")) {
                    b[r][c] = (r+c) % 6 == 1 ? 0 : 2*a[r][c] + (r+2*c) % 5;
                } else {
                    b[r][c] = (2*r+c) % 8 == 0 ? 0 : (r % 6 + 1) * (1 + c % 3) + (7*r + 11*c) % 9;
                }
            }
        }
        return HpRepTuning.select(a, b, seed);
    }

    @Test void matchesEveryOriginalTrialAndChosenWidth() throws Exception {
        Map<String,HpRepTuning.Result> results = new HashMap<>();
        var source = Objects.requireNonNull(getClass().getResourceAsStream("/hprep/tuning-original.tsv"));
        int checked = 0;
        try (var reader = new BufferedReader(new InputStreamReader(source, StandardCharsets.UTF_8))) {
            assertEquals("profile\tseed\th\ttrial\tscc\tmean_scc\tselected_h", reader.readLine());
            for (String line; (line = reader.readLine()) != null;) {
                String[] v = line.split("\t");
                var result = results.computeIfAbsent(v[0] + "/" + v[1], k -> select(v[0], Integer.parseInt(v[1])));
                int h = Integer.parseInt(v[2]);
                int j = Integer.parseInt(v[3]) - 1;
                assertEquals(Integer.parseInt(v[6]), result.h());
                assertEquals(Double.parseDouble(v[4]), result.widths().get(h).trials()[j], 1e-12, line);
                assertEquals(Double.parseDouble(v[5]), result.widths().get(h).mean(), 1e-12, line);
                checked++;
            }
        }
        assertEquals(4, results.size());
        assertEquals(190, checked);
        assertEquals(checked, results.values().stream().mapToInt(r -> r.widths().size() * 10).sum());
    }

    @Test void reportsUndefinedWidthForConstantOrEmptyTrainingData() {
        double[][] first = {{1, 1, 1, 1}, {1, 1, 1, 1}};
        double[][] empty = {{0, 0, 0, 0}, {0, 0, 0, 0}};
        var sparse = assertThrows(IllegalArgumentException.class, () -> HpRepTuning.select(empty, first, 9));
        assertTrue(sparse.getMessage().contains("Fewer than four"));
        var ratio = assertThrows(IllegalArgumentException.class, () -> HpRepTuning.select(first, empty, 9));
        assertTrue(ratio.getMessage().contains("undefined ratio"));
    }
}
