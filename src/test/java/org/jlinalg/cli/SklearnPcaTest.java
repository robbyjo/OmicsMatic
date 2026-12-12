/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.jlinalg.stats.SklearnPca;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SklearnPcaTest {
    @TempDir Path temp;

    @Test void centeredScoresReconstructDataAndMatchSampleVariance() {
        double[][] x = {{0, 3, -1}, {2, 4, 1}, {3, 0, 2}, {7, 4, 1}, {3, 0, 8}};
        for (var basis : SklearnPca.Orientation.values()) {
            var fit = SklearnPca.fit(x, null, null, basis);
            for (int i = 0; i < x.length; i++) {
                for (int j = 0; j < x[i].length; j++) {
                    double value = fit.means()[j];
                    for (int k = 0; k < 3; k++) value += fit.scores()[i][k] * fit.loadings()[j][k];
                    assertEquals(x[i][j], value, 1e-12);
                }
            }
            for (int k = 0; k < 3; k++) {
                double sum = 0;
                for (double[] row : fit.scores()) sum += row[k] * row[k];
                assertEquals(fit.explainedVariance()[k], sum / (x.length - 1), 1e-12);
                double max = 0;
                for (double[] row : basis == SklearnPca.Orientation.SAMPLE ? fit.scores() : fit.loadings()) {
                    if (Math.abs(row[k]) > Math.abs(max)) max = row[k];
                }
                assertTrue(max > 0);
            }
            assertEquals(0, fit.noiseVariance());
        }
        assertThrows(IllegalArgumentException.class, () -> SklearnPca.fit(x, 7, null, SklearnPca.Orientation.SAMPLE));
    }

    @Test void fractionUsesStrictBoundaryAndConstantInputsRetainUndefinedRatios() {
        double[][] tied = {{-1,0}, {1,0}, {0,-1}, {0,1}};
        var initial = SklearnPca.fit(tied, null, null, SklearnPca.Orientation.SAMPLE);
        double firstRatio = initial.explainedVarianceRatio()[0];
        assertEquals(2, SklearnPca.fit(tied, null, firstRatio, SklearnPca.Orientation.SAMPLE).singularValues().length);
        assertEquals(1, SklearnPca.fit(tied, 1, firstRatio, SklearnPca.Orientation.SAMPLE).singularValues().length);
        assertTrue(initial.nonUniqueAxes());
        var signTie = SklearnPca.fit(new double[][] {{-1}, {1}}, 1, null, SklearnPca.Orientation.SAMPLE);
        assertTrue(signTie.ambiguousSign());
        assertFalse(signTie.nonUniqueAxes());
        var flat = SklearnPca.fit(new double[][] {{3, 4}, {3, 4}}, null, 0.8, SklearnPca.Orientation.FEATURE);
        assertTrue(flat.zeroTotalVariance());
        assertEquals(1, flat.explainedVarianceRatio().length);
        assertTrue(Double.isNaN(flat.explainedVarianceRatio()[0]));
    }

    @Test void singleObservationAndZeroComponentsMatchSourceShapes() {
        var single = SklearnPca.fit(new double[][] {{2, 5}}, null, null, SklearnPca.Orientation.SAMPLE);
        assertArrayEquals(new double[] {2, 5}, single.means());
        assertEquals(0, single.singularValues()[0]);
        assertTrue(Double.isNaN(single.explainedVariance()[0]));
        assertTrue(Double.isNaN(single.explainedVarianceRatio()[0]));
        var empty = SklearnPca.fit(new double[][] {{0}, {2}}, 0, null, SklearnPca.Orientation.FEATURE);
        assertEquals(0, empty.singularValues().length);
        assertEquals(0, empty.scores()[0].length);
        assertEquals(2, empty.noiseVariance(), 1e-12);
    }

    @Test void commandPreservesLabelsAndReportsMissingAndInvalidInput() throws Exception {
        Path input = temp.resolve("matrix.tsv");
        Files.writeString(input, "sample\t01\tNA\n01\t0\t4\nNA\t1\t5\nx\t3\t2\n");
        Path fit = temp.resolve("fit");
        assertEquals(0, run(input, fit));
        assertEquals(List.of("sample", "01", "NA", "x"), Files.readAllLines(fit.resolve("scores.tsv"))
                .stream().map(s -> s.split("\\t")[0]).toList());
        assertEquals(List.of("feature", "01", "NA"), Files.readAllLines(fit.resolve("loadings.tsv"))
                .stream().map(s -> s.split("\\t")[0]).toList());
        assertEquals(3, run(temp.resolve("missing"), temp.resolve("skipped")));
        assertTrue(Files.readString(temp.resolve("skipped/WARNINGS.md")).contains("SKIP3"));
        Files.writeString(input, "sample\tf\na\tNaN\nb\t1\n");
        assertEquals(2, run(input, temp.resolve("invalid")));
        assertTrue(Files.readString(temp.resolve("invalid/WARNINGS.md")).contains("finite numeric value"));
        assertFalse(Files.exists(temp.resolve("invalid/scores.tsv")));
    }

    private int run(Path matrix, Path out) {
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(new String[]{"sklearn", "pca", "--matrix", matrix.toString(),
                    "--out", out.toString(), "--no-config", "--no-log"}, stream, stream);
        }
    }
}
